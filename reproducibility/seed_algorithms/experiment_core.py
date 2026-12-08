"""Exact forward seed evaluation. AI-assisted implementation; see research/ai_usage.md.

The group's minimizer, syncmer and BPE implementations remain the selectors.
Truth coordinates enter scoring only; lookup uses sequence and reference index.
"""
from collections import Counter, defaultdict
import json
import numpy as np

import bpe
from minimizer import minimizers
from syncmer import syncmers
from study import full_span_match

DNA = frozenset('ACGT')


def select(sequence, config, merges=()):
    sequence = sequence.upper().replace('U','T')
    method = config['method']
    if method in ('minimizer','short_k_minimizer'):
        raw = minimizers(sequence,config['k'],config['w'],canonical=False)
    elif method == 'syncmer':
        raw = syncmers(sequence,config['k'],config['s'],config['t'],canonical=False)
    elif method == 'bpe':
        raw = bpe.encode(sequence,merges[:config['merges']])
    else:
        raise ValueError(f'Unknown method {method}')
    seeds = [(int(x[0]),x[1]) for x in raw if x[1] and set(x[1])<=DNA]
    if any(p<0 or p+len(x)>len(sequence) or sequence[p:p+len(x)]!=x for p,x in seeds):
        raise ValueError('Selector violated forward-seed interval contract')
    if len(seeds)!=len(set(seeds)):
        raise ValueError('Duplicate selected occurrence')
    return seeds


def validate_map(query, mapping, reference_length):
    a=np.asarray(mapping)
    if a.ndim!=1 or len(a)!=len(query) or (len(a) and not np.issubdtype(a.dtype,np.integer)):
        raise ValueError('Coordinate map must be one integer per query base')
    if np.any(a < -1) or np.any(a >= reference_length):
        raise ValueError('Coordinate outside reference')
    mapped=a[a>=0]
    if len(mapped)>1 and np.any(np.diff(mapped)<=0):
        raise ValueError('Mapped coordinates must be strictly increasing')


class ExactIndex:
    def __init__(self,reference,seeds,frequency_cache=None):
        self.reference=reference
        self.positions=defaultdict(list)
        for p,x in seeds:
            if not x or set(x)-DNA or p<0 or reference[p:p+len(x)]!=x:
                raise ValueError('Invalid reference seed')
            self.positions[x].append(int(p))
        if any(len(v)!=len(set(v)) for v in self.positions.values()):
            raise ValueError('Duplicate reference occurrence')
        self.positions={k:sorted(v) for k,v in self.positions.items()}
        self._frequency_cache={} if frequency_cache is None else frequency_cache

    def frequency(self,text):
        n=len(text)
        key=(self.reference,n)
        if key not in self._frequency_cache:
            self._frequency_cache[key]=Counter(
                x for p in range(len(self.reference)-n+1)
                if set(x:=self.reference[p:p+n])<=DNA)
        return self._frequency_cache[key].get(text,0)

    def serialize(self):
        return (json.dumps(self.positions,sort_keys=True,separators=(',',':'))+'\n').encode()

    def hits(self,query_seeds):
        candidates=set()
        count=0
        for _,x in query_seeds:
            positions=self.positions.get(x,())
            count+=len(positions)
            candidates.update(positions)
        return dict(hit_pairs=count,candidate_positions=len(candidates))


def score_query(reference,query,query_to_ref,seeds,index):
    """Lookup all exact pairs, then score using independently supplied correspondence."""
    if index.reference!=reference:
        raise ValueError('Index and scoring reference differ')
    validate_map(query,query_to_ref,len(reference))
    if len(seeds)!=len(set(seeds)):
        raise ValueError('Duplicate query occurrence')
    totals=index.hits(seeds)
    correct=informative=0
    lengths={}
    for q,x in seeds:
        if not x or set(x)-DNA or q<0 or q+len(x)>len(query) or query[q:q+len(x)]!=x:
            raise ValueError('Invalid query seed')
        positions=index.positions.get(x,())
        frequency=index.frequency(x)
        r=int(query_to_ref[q])
        is_correct=(r in positions and full_span_match(query_to_ref,q,r,len(x))
                    and reference[r:r+len(x)]==x)
        is_informative=is_correct and frequency==1
        correct+=int(is_correct); informative+=int(is_informative)
        rec=lengths.setdefault(len(x),dict(length=len(x),query_seed_count=0,
             full_frequency_sum=0,index_frequency_sum=0,unique_query_seeds=0,
             hit_pairs=0,correct_hits=0,informative_hits=0))
        rec['query_seed_count']+=1
        rec['full_frequency_sum']+=frequency
        rec['index_frequency_sum']+=len(positions)
        rec['unique_query_seeds']+=int(frequency==1)
        rec['hit_pairs']+=len(positions)
        rec['correct_hits']+=int(is_correct)
        rec['informative_hits']+=int(is_informative)
    totals.update(query_seed_count=len(seeds),correct_hits=correct,informative_hits=informative,
                  any_correct=int(correct>0),informative=int(informative>0),
                  no_seed=int(not seeds),no_hit=int(totals['hit_pairs']==0),
                  query_length=len(query),callable_bases=sum(b in DNA for b in query))
    return totals,[lengths[k] for k in sorted(lengths)]


def retention(baseline,query,baseline_seeds,query_seeds,query_to_ref,offset=0,eligible=None):
    """Content and reselection on the same baseline denominator, with whole-span eligibility."""
    validate_map(query,query_to_ref,offset+len(baseline))
    if eligible is not None:
        eligible=np.asarray(eligible)
        if eligible.ndim!=1 or len(eligible)!=len(baseline) or eligible.dtype!=np.dtype(bool):
            raise ValueError('Eligibility mask must be boolean and cover the baseline')
    inverse={int(r):q for q,r in enumerate(query_to_ref) if r>=0}
    selected=set(query_seeds)
    selected_starts={int(query_to_ref[q]) for q,_ in query_seeds if query_to_ref[q]>=0}
    by_length={}
    for p,x in baseline_seeds:
        if p<0 or p+len(x)>len(baseline) or baseline[p:p+len(x)]!=x:
            raise ValueError('Invalid baseline seed')
        if eligible is not None and not all(eligible[p:p+len(x)]):
            continue
        row=by_length.setdefault(len(x),dict(length=len(x),baseline_count=0,
                                            content_surviving=0,selected_surviving=0,start_preserved=0))
        row['baseline_count']+=1
        r=offset+p; q=inverse.get(r)
        content=(q is not None and full_span_match(query_to_ref,q,r,len(x))
                 and query[q:q+len(x)]==x)
        row['content_surviving']+=int(content)
        row['selected_surviving']+=int(content and (q,x) in selected)
        row['start_preserved']+=int(r in selected_starts)
    keys=('baseline_count','content_surviving','selected_surviving','start_preserved')
    totals={key:sum(x[key] for x in by_length.values()) for key in keys}
    n=totals['baseline_count']; c=totals['content_surviving']
    totals.update(content_retention=totals['content_surviving']/n if n else None,
                  selected_retention=totals['selected_surviving']/n if n else None,
                  conditional_reselection=totals['selected_surviving']/c if c else None)
    return totals,[by_length[k] for k in sorted(by_length)]


def mutate(source,kind,p,rng,offset=0):
    if kind not in ('none','substitution','insertion','deletion') or not 0<=p<=1:
        raise ValueError('Invalid mutation condition')
    query=[]; mapping=[]; events=[]
    for i in range(len(source)+1):
        if kind=='insertion' and rng.random()<p:
            b=str(rng.choice(list('ACGT')))
            events.append(dict(kind=kind,source_position=i,query_position=len(query),before='',after=b))
            query.append(b);mapping.append(-1)
        if i==len(source):
            break
        b=source[i]
        if kind=='deletion' and rng.random()<p:
            events.append(dict(kind=kind,source_position=i,query_position=len(query),before=b,after=''))
            continue
        if kind=='substitution' and rng.random()<p:
            new=str(rng.choice([x for x in 'ACGT' if x!=b]))
            events.append(dict(kind=kind,source_position=i,query_position=len(query),before=b,after=new))
            b=new
        query.append(b);mapping.append(offset+i)
    return ''.join(query),np.asarray(mapping,dtype=np.int64),events


def gap_neighborhood_mask(reference_to_query,query_to_reference,radius=32):
    """Exclude ±radius reference bases around internal deleted bases/insertion sites."""
    r2q=np.asarray(reference_to_query);q2r=np.asarray(query_to_reference)
    mask=np.zeros(len(r2q),dtype=bool)
    mapped=np.flatnonzero(r2q>=0)
    if not len(mapped):
        return np.ones(len(r2q),dtype=bool)
    lo,hi=int(mapped[0]),int(mapped[-1])+1
    spans=[(int(c),int(c)+1) for c in np.flatnonzero(r2q[lo:hi]<0)+lo]
    mapped_q=np.flatnonzero(q2r>=0)
    if len(mapped_q):
        for q in range(int(mapped_q[0]),int(mapped_q[-1])+1):
            if q2r[q]<0:
                right=q+1
                while right<len(q2r) and q2r[right]<0:
                    right+=1
                if right<len(q2r):
                    c=int(q2r[right]);spans.append((c,c))
    for a,b in spans:
        mask[max(lo,a-radius):min(hi,b+radius)]=True
    return mask
