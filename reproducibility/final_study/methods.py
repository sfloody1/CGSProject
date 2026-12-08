"""Adapters preserving the group's forward selection and ranked BPE semantics.

AI-assisted extension. Historical implementations remain unmodified in seed_algorithms.
"""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'seed_algorithms'))
import bpe
from minimizer import minimizers
from syncmer import syncmers
DNA = frozenset('ACGT')

def normalize(s): return s.upper().replace('U','T')

def train(records, count):
    return bpe.train([normalize(s) for s in records], count, min_count=2)

def encode_vectorized(seq, merges):
    """Exact batch-ranked algorithm, including newly available earlier ranks.

    A dense pair-rank table makes each scan vectorized; every scan chooses the
    currently earliest rule and merges its nonoverlapping leftmost occurrences,
    exactly as the original encoder. Invalid bases are separate hard boundaries.
    """
    seq=normalize(seq)
    vocab={x:i for i,x in enumerate('ACGT')}
    for a,b in merges:
        for t in (a,b,a+b):
            if t not in vocab: vocab[t]=len(vocab)
    texts=list(vocab)
    n=len(vocab)
    ranks=np.full(n*n,len(merges),dtype=np.int32)
    newids=np.empty(len(merges),dtype=np.int32)
    for r,(a,b) in enumerate(merges):
        ranks[vocab[a]*n+vocab[b]]=r
        newids[r]=vocab[a+b]
    out=[]
    for base,span in bpe._acgu_spans(seq):
        lookup=np.zeros(256,dtype=np.int32)
        for c in 'ACGT': lookup[ord(c)]=vocab[c]
        tokens=lookup[np.frombuffer(span.encode(),dtype=np.uint8)]
        starts=np.arange(base,base+len(span),dtype=np.int32)
        while len(tokens)>1 and len(merges):
            rr=ranks[tokens[:-1]*n+tokens[1:]]
            best=int(rr.min())
            if best==len(merges): break
            idx=np.flatnonzero(rr==best)
            # Adjacent matching starts overlap; retain alternate starts per run.
            newrun=np.r_[True,np.diff(idx)>1]
            beginnings=np.maximum.accumulate(np.where(newrun,np.arange(len(idx)),0))
            idx=idx[(np.arange(len(idx))-beginnings)%2==0]
            tokens[idx]=newids[best]
            keep=np.ones(len(tokens),dtype=bool);keep[idx+1]=False
            tokens=tokens[keep];starts=starts[keep]
        out.extend((int(p),texts[int(t)]) for p,t in zip(starts,tokens))
    return out

def select(seq, config, merges=()):
    seq=normalize(seq)
    if config['method']=='minimizer':
        raw=minimizers(seq,config['k'],config['w'],canonical=False)
    elif config['method']=='syncmer':
        raw=syncmers(seq,config['k'],config['s'],config['t'],canonical=False)
    elif config['method']=='closed_syncmer':
        # Preserve the group's union-of-open-rules definition and tie policy.
        raw=sorted(set(syncmers(seq,config['k'],config['s'],0,canonical=False)) |
                   set(syncmers(seq,config['k'],config['s'],config['k']-config['s'],canonical=False)))
    elif config['method']=='bpe':
        raw=encode_vectorized(seq,merges) if len(seq)>10000 else bpe.encode(seq,merges)
    else: raise ValueError(config['method'])
    return [(int(v[0]),v[1]) for v in raw if v[1] and set(v[1])<=DNA]

def fasta(path):
    lines=Path(path).read_text().splitlines()
    if sum(line.startswith('>') for line in lines)!=1:
        raise ValueError('Reference FASTA must contain exactly one record')
    return ''.join(x.strip() for x in lines if x and not x.startswith('>')).upper().replace('U','T')

def records(path):
    out=[];seq=[]
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if seq: out.append(normalize(''.join(seq)));seq=[]
        else: seq.append(line.strip())
    if seq: out.append(normalize(''.join(seq)))
    return out
