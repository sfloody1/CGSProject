"""Reproducible coronavirus seed experiments. AI-assisted; see research/ai_usage.md.

CLI stages: freeze, smoke, simulate, real. Calibration is a separate approved-grid
command: python3 research/calibrate_existing.py --output results/calibration.
All primary selections are forward. Exact lookup never receives truth coordinates.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
from experiment_core import (select, ExactIndex, score_query, retention, mutate,
                             validate_map, gap_neighborhood_mask)
from study import load_study_sequences

FASTA=Path('covid_genomes/ncbi_dataset/data/genomic.fna')
REF='NC_045512.2'
CONDITIONS=[('none',0),('substitution',0.005),('substitution',0.04),
            ('substitution',0.20),('insertion',0.01),('deletion',0.01)]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path,value):
    Path(path).write_text(json.dumps(value,indent=2,sort_keys=True,allow_nan=False)+'\n')


def save_csv(path,rows):
    if not rows:
        raise ValueError(f'No rows for {path}')
    fields=list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)


def read_model(path):
    pairs=[tuple(x) for x in json.loads(Path(path).read_text())]
    symbols=set('ACGT');seen=set()
    for pair in pairs:
        if len(pair)!=2 or pair in seen or any(x not in symbols for x in pair):
            raise ValueError('Malformed ordered merge model')
        seen.add(pair);symbols.add(''.join(pair))
    return pairs


def indexes(reference,configs,merges):
    cache={}
    return {c['id']:ExactIndex(reference,select(reference,c,merges),cache) for c in configs}


def freeze(args):
    out=args.output;out.mkdir(parents=True,exist_ok=False)
    calibration=json.loads((args.calibration/'candidate_configurations.json').read_text())
    candidates=calibration['selected_candidates']
    if not candidates:
        raise ValueError('No matched-density triples; group amendment required')
    configs=[]
    for i,triple in enumerate(candidates):
        budget='low' if i==0 else 'high'
        for c in triple['configurations']:
            x={k:v for k,v in c.items() if k in ('method','k','w','s','t','merges')}
            x.update(id=f"{x['method']}_{budget}",budget=budget,diagnostic=False)
            configs.append(x)
    control=calibration['short_k']
    if control:
        c=control['configuration']
        configs.append(dict(id='minimizer_short',budget='low',method='short_k_minimizer',
                            k=c['k'],w=c['w'],diagnostic=True,matched=control['matched']))
    model=args.calibration/'training_merges.json'
    (out/'bpe_merges.json').write_bytes(model.read_bytes())
    merges=read_model(out/'bpe_merges.json')
    seqs=load_study_sequences(FASTA);reference=seqs[REF]
    # Lock decisions before calculating held-out/reference specificity statistics.
    commitment_paths=[Path(x) for x in ('experiment.py','experiment_core.py','bpe.py',
        'minimizer.py','syncmer.py','study.py','accessions.txt','research/research_plan.md',
        'research/protocol_amendments.md')]+[FASTA,out/'bpe_merges.json']
    commitment_paths.extend(args.maps/f'{a}.npz' for a in seqs if a!=REF)
    save_json(out/'selection_commitment.json',dict(
        time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),configs=configs,
        split=dict(training=[0,10000],calibration=[10000,15000],evaluation=[15000,len(reference)]),
        seeds=list(range(2026120701,2026120706)),conditions=CONDITIONS,
        source_length=150,per_replicate=200,orientation='forward',gap_radius=32,
        primary=['informative','hit_pairs','candidate_positions'],
        secondary=['any_correct','no_seed','no_hit','content_retention','selected_retention'],
        inputs={str(p):sha(p) for p in commitment_paths},
        assertion='Written before held-out specificity summaries or any recovery/conservation outcomes'))
    inds=indexes(reference,configs,merges)
    (out/'indexes').mkdir();(out/'models').mkdir();rows=[];freq_rows=[]
    for c in configs:
        index=inds[c['id']];data=index.serialize()
        (out/'indexes'/f"{c['id']}.json").write_bytes(data)
        model_bytes=len((json.dumps([list(x) for x in merges[:c['merges']]],separators=(',',':'))+'\n').encode()) if c['method']=='bpe' else 0
        if c['method']=='bpe':
            (out/'models'/f"{c['id']}.json").write_text(json.dumps([list(x) for x in merges[:c['merges']]],separators=(',',':'))+'\n')
        for split,a,b in [('training',0,10000),('calibration',10000,15000),
                          ('held_out',15000,len(reference)),('full_index',0,len(reference))]:
            seeds=select(reference[a:b],c,merges);lengths=[len(x) for _,x in seeds]
            gaps=np.diff([p for p,_ in seeds])
            unique=sum(index.frequency(x)==1 for _,x in seeds)
            rows.append(dict(config_id=c['id'],budget=c['budget'],method=c['method'],split=split,
                start=a,end=b,seed_count=len(seeds),callable_bases=b-a,density=len(seeds)/(b-a),
                mean_length=float(np.mean(lengths)) if lengths else None,
                median_length=float(np.median(lengths)) if lengths else None,
                min_length=min(lengths) if lengths else None,max_length=max(lengths) if lengths else None,
                gap_cv=float(np.std(gaps)/np.mean(gaps)) if len(gaps) else None,
                max_gap=int(np.max(gaps)) if len(gaps) else None,
                unique_seed_count=unique,unique_fraction=unique/len(seeds) if seeds else None,
                index_bytes=len(data),model_bytes=model_bytes,total_bytes=len(data)+model_bytes))
        hist=Counter((len(x),index.frequency(x),len(index.positions[x])) for _,x in select(reference,c,merges))
        freq_rows.extend(dict(config_id=c['id'],length=l,full_frequency=f,index_frequency=g,
                              selected_occurrences=n) for (l,f,g),n in sorted(hist.items()))
    save_csv(out/'reference_metrics.csv',rows);save_csv(out/'reference_frequency.csv',freq_rows)
    protocol=dict(version=1,reference=REF,accessions=list(seqs),configs=configs,
        training=[0,10000],calibration=[10000,15000],evaluation=[15000,len(reference)],
        fragment_length=150,real_stride=75,per_replicate=200,
        seeds=list(range(2026120701,2026120706)),smoke_seed=2026120799,
        conditions=[dict(id=i,kind=k,p=p) for i,(k,p) in enumerate(CONDITIONS)],
        orientation='forward',rng='numpy.Generator(PCG64(SeedSequence([replicate_seed,condition_id,fragment_id])))',
        source_sampling='PCG64(replicate_seed), with replacement; same starts across conditions',
        insertion_sites='all L+1 interbase sites including both ends',gap_radius=32,
        gap_mask='[gap_ref_start-32,gap_ref_end+32), internal gaps; insertion start=end',
        fragment_sensitivity='exclude entire fragment if any mapped base touches mask or any inserted base is present',
        retention_sensitivity='exclude baseline seeds whose whole interval intersects mask; internal deletion elsewhere remains loss',
        primary=['informative','hit_pairs','candidate_positions'],
        always_report=['any_correct','no_seed','no_hit'],
        density_drift_flag='full-index max/min >1.10 within each calibrated triple; no retuning',
        maps=str(args.maps),calibration_source=str(args.calibration),
        status='FROZEN before smoke and final recovery/conservation outcomes',
        python=sys.version,numpy=np.__version__,platform=platform.platform())
    save_json(out/'protocol.json',protocol)
    sources=['experiment.py','experiment_core.py','bpe.py','minimizer.py','syncmer.py','study.py',
             'accessions.txt','research/calibrate_existing.py']
    paths=[Path(x) for x in sources]+[FASTA,model,args.calibration/'calibration.csv',
                                   args.calibration/'candidate_configurations.json']
    paths.extend(args.maps/f'{a}.npz' for a in seqs if a!=REF)
    paths.extend(out.glob('*.json'));paths.extend((out/'indexes').glob('*.json'))
    paths.extend((out/'models').glob('*.json'))
    paths.extend(out.glob('*.csv'))
    save_json(out/'freeze_manifest.json',dict(time_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
        inputs={str(p):sha(p) for p in paths},calibration_only_before_freeze=True,
        human_methodology_authority='User approved plan and amendments in conversation',
        evidence_limits='AI-assisted implementation; course compliance is not certified'))
    print(json.dumps(dict(status='frozen',configs=configs),indent=2))


def load_frozen(out):
    manifest=json.loads((out/'freeze_manifest.json').read_text())
    changed=[p for p,h in manifest['inputs'].items() if not Path(p).exists() or sha(p)!=h]
    if changed:
        raise ValueError(f'Frozen input identity changed: {changed}')
    protocol=json.loads((out/'protocol.json').read_text())
    seqs=load_study_sequences(FASTA);merges=read_model(out/'bpe_merges.json')
    return protocol,seqs,merges,indexes(seqs[REF],protocol['configs'],merges)


def receipt(out,stage,started,paths):
    save_json(out/f'{stage}_receipt.json',dict(command=sys.argv,elapsed_seconds=time.time()-started,
        status='completed',freeze_sha256=sha(out/'freeze_manifest.json'),
        outputs={str(p):sha(p) for p in paths},python=sys.version,numpy=np.__version__))


def simulate(args,smoke=False):
    started=time.time();out=args.output
    protocol,seqs,merges,inds=load_frozen(out);reference=seqs[REF]
    stage='smoke' if smoke else 'simulation';dest=out/stage;dest.mkdir(exist_ok=False)
    all_rows=[];length_rows=[];survival_rows=[]
    seeds=[protocol['smoke_seed']] if smoke else protocol['seeds']
    count=20 if smoke else protocol['per_replicate']
    with (dest/'queries.jsonl').open('w') as queries:
        for replicate_seed in seeds:
            starts=np.random.Generator(np.random.PCG64(replicate_seed)).integers(15000,len(reference)-150+1,size=count)
            for condition in protocol['conditions']:
                for i,start in enumerate(starts):
                    start=int(start);source=reference[start:start+150]
                    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence([replicate_seed,condition['id'],i])))
                    query,mapping,events=mutate(source,condition['kind'],condition['p'],rng,offset=start)
                    identifier=f"{replicate_seed}:{condition['id']}:{i}"
                    query_record=dict(query_id=identifier,replicate_seed=replicate_seed,condition_id=condition['id'],
                        source_start=start,source_length=150,query=query,query_to_ref=mapping.tolist(),events=events)
                    queries.write(json.dumps(query_record,sort_keys=True,separators=(',',':'))+'\n')
                    common=dict(query_id=identifier,replicate_seed=replicate_seed,condition_id=condition['id'],
                        kind=condition['kind'],p=condition['p'],source_start=start,event_count=len(events),
                        realized_divergence=len(events)/(150+sum(e['kind']=='insertion' for e in events)))
                    for c in protocol['configs']:
                        selected=select(query,c,merges);base=select(source,c,merges)
                        metrics,by_length=score_query(reference,query,mapping,selected,inds[c['id']])
                        survival,survival_length=retention(source,query,base,selected,mapping,offset=start)
                        meta=dict(**common,config_id=c['id'],method=c['method'],budget=c['budget'])
                        expectation=(sum((1-condition['p'])**len(x) for _,x in base)/len(base)
                                     if base and condition['kind'] in ('none','substitution') else None)
                        all_rows.append(dict(**meta,**metrics,**survival,content_expectation=expectation))
                        length_rows.extend(dict(**meta,**row) for row in by_length)
                        survival_rows.extend(dict(**meta,**row) for row in survival_length)
            print(f'{stage}: completed replicate {replicate_seed}',flush=True)
    save_csv(dest/'per_query_metrics.csv',all_rows)
    save_csv(dest/'query_lengths.csv',length_rows)
    save_csv(dest/'survival_lengths.csv',survival_rows)
    receipt(out,stage,started,list(dest.iterdir()))


def alignment_span(reference,query,r2q,q2r,lower,upper):
    paired=np.flatnonzero((q2r>=lower)&(q2r<upper))
    if not len(paired):
        raise ValueError('No aligned support in evaluation interval')
    qlo,qhi=int(paired[0]),int(paired[-1])+1
    rlo,rhi=int(q2r[qlo]),int(q2r[qhi-1])+1
    A=len(paired);S=sum(reference[int(q2r[q])]!=query[q] for q in paired)
    I=int(np.sum(q2r[qlo:qhi]<0));D=int(np.sum(r2q[rlo:rhi]<0))
    return dict(query_start=qlo,query_end=qhi,reference_start=rlo,reference_end=rhi,
                aligned_pairs=A,substitutions=S,inserted_bases=I,deleted_bases=D,
                divergence=(S+I+D)/(A+I+D),substitution_fraction=S/A)


def real(args):
    started=time.time();out=args.output
    protocol,seqs,merges,inds=load_frozen(out);reference=seqs[REF]
    dest=out/'real';dest.mkdir(exist_ok=False)
    all_rows=[];length_rows=[];survival_rows=[];retention_rows=[];coverage=[]
    with (dest/'queries.jsonl').open('w') as queries:
        for accession,query_genome in seqs.items():
            if accession==REF:continue
            with np.load(Path(protocol['maps'])/f'{accession}.npz') as maps:
                q2r=maps['query_to_ref'];r2q=maps['ref_to_query']
            validate_map(query_genome,q2r,len(reference))
            span=alignment_span(reference,query_genome,r2q,q2r,15000,len(reference))
            whole=alignment_span(reference,query_genome,r2q,q2r,0,len(reference))
            mask=gap_neighborhood_mask(r2q,q2r,32)
            qlo,qhi=span['query_start'],span['query_end']
            starts=list(range(qlo,qhi-150+1,75))
            if qhi-qlo>=150 and (not starts or starts[-1]!=qhi-150):starts.append(qhi-150)
            eligible=np.zeros(len(reference)-15000,dtype=bool)
            eligible[span['reference_start']-15000:span['reference_end']-15000]=True
            masked_eligible=eligible & ~mask[15000:]
            metadata=dict(accession=accession,divergence=span['divergence'],whole_divergence=whole['divergence'])
            n_masked=0
            for i,start in enumerate(starts):
                query=query_genome[start:start+150];mapping=q2r[start:start+150]
                if set(query)-set('ACGT'):raise ValueError('Noncallable real fragment')
                safe=bool(np.all(mapping>=0) and not np.any(mask[mapping]))
                n_masked+=int(safe)
                identifier=f'{accession}:{start}'
                queries.write(json.dumps(dict(query_id=identifier,accession=accession,query_start=start,
                    query=query,query_to_ref=mapping.tolist(),gap_mask_eligible=safe),sort_keys=True,separators=(',',':'))+'\n')
                for c in protocol['configs']:
                    metrics,by_length=score_query(reference,query,mapping,select(query,c,merges),inds[c['id']])
                    meta=dict(**metadata,query_id=identifier,query_start=start,config_id=c['id'],method=c['method'],budget=c['budget'],gap_mask_eligible=int(safe))
                    all_rows.append(dict(**meta,**metrics))
                    length_rows.extend(dict(**meta,**row) for row in by_length)
            for c in protocol['configs']:
                base=select(reference[15000:],c,merges)
                variant=select(query_genome[qlo:qhi],c,merges)
                for view,eligibility in [('all',eligible),('outside_gap32',masked_eligible)]:
                    total,by_length=retention(reference[15000:],query_genome[qlo:qhi],base,variant,
                                              q2r[qlo:qhi],offset=15000,eligible=eligibility)
                    meta=dict(**metadata,config_id=c['id'],method=c['method'],budget=c['budget'],view=view)
                    retention_rows.append(dict(**meta,**total,eligible_reference_bases=int(np.sum(eligibility))))
                    survival_rows.extend(dict(**meta,**row) for row in by_length)
            coverage.append(dict(accession=accession,**span,whole_divergence=whole['divergence'],
                fragments=len(starts),outside_gap32_fragments=n_masked,eligible_reference_bases=int(np.sum(eligible)),
                outside_gap32_reference_bases=int(np.sum(masked_eligible)),gap32_masked_reference_bases=int(np.sum(mask[15000:]))))
            print(f'real: completed {accession}, {len(starts)} fragments',flush=True)
    for name,rows in [('per_query_metrics',all_rows),('query_lengths',length_rows),
                      ('retention',retention_rows),('survival_lengths',survival_rows),('coverage',coverage)]:
        save_csv(dest/f'{name}.csv',rows)
    receipt(out,'real',started,list(dest.iterdir()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['freeze','smoke','simulate','real'])
    parser.add_argument('--output',type=Path,default=Path('results/final'))
    parser.add_argument('--calibration',type=Path,default=Path('results/calibration'))
    parser.add_argument('--maps',type=Path,default=Path('research/evidence/alignment_preflight/regenerated/maps'))
    args=parser.parse_args()
    if args.stage=='freeze':freeze(args)
    elif args.stage=='real':real(args)
    else:simulate(args,smoke=args.stage=='smoke')


if __name__=='__main__':main()
