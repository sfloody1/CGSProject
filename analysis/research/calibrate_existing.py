"""AI-assisted mechanical calibration of the group's existing selectors.

Implements only the user-approved density grid and tie rules, not the final
simulation or downstream framework. Outputs are candidate artifacts, NOT a
final protocol freeze. See research/ai_usage.md and protocol_amendments.md.
Run from repository root: python3 research/calibrate_existing.py --output PATH
"""
import argparse
import csv
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bpe
from minimizer import minimizers
from syncmer import syncmers
from study import load_study_sequences


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def row(kind, params, selections, sequence):
    assert all(0 <= p < p + len(s) <= len(sequence) and
               sequence[p:p+len(s)] == s and set(s) <= set("ACGT")
               for p, s, *_ in selections)
    return dict(method=kind, **params, count=len(selections),
                callable_bases=len(sequence), density=len(selections)/len(sequence),
                mean_length=sum(len(x[1]) for x in selections)/len(selections) if selections else None,
                min_length=min((len(x[1]) for x in selections),default=None),
                max_length=max((len(x[1]) for x in selections),default=None))


def nearest(candidates, target, keys):
    target_fraction = Fraction(str(target))
    return min(candidates, key=lambda x: (
        abs(Fraction(str(x['density']))-target_fraction), tuple(x[k] for k in keys)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    started = time.time()
    fasta = Path('covid_genomes/ncbi_dataset/data/genomic.fna')
    ref = load_study_sequences(fasta)['NC_045512.2']
    training, calibration = ref[:10000], ref[10000:15000]
    if set(training + calibration) - set('ACGT'):
        raise ValueError('This bounded calibration assumes the verified all-ACGT input')
    rules = bpe.train(training, 2048, min_count=2)
    if len(rules) != len(set(rules)):
        raise ValueError('Duplicate BPE pair rules are invalid')
    symbols = set('ACGT')
    for a, b in rules:
        if a not in symbols or b not in symbols:
            raise ValueError('BPE rule uses a token unavailable at its rank')
        symbols.add(a+b)
    write_json(args.output/'training_merges.json', rules)
    rows = []
    for w in range(2, 33):
        rows.append(row('minimizer', dict(k=21,w=w),
                        minimizers(calibration,21,w,canonical=False),calibration))
    for s in range(3,21):
        for t in sorted({0,(21-s)//2}):
            rows.append(row('syncmer', dict(k=21,s=s,t=t),
                            syncmers(calibration,21,s,t,canonical=False),calibration))
    actual_counts = sorted({min(n,len(rules)) for n in (128,512,2048)})
    for n in actual_counts:
        rows.append(row('bpe', dict(merges=n), bpe.encode(calibration,rules[:n]),calibration))
    triples = []
    for target in [x for x in rows if x['method']=='bpe']:
        mi = nearest([x for x in rows if x['method']=='minimizer'],target['density'],('k','w'))
        sy = nearest([x for x in rows if x['method']=='syncmer'],target['density'],('k','s','t'))
        triple = [target,mi,sy]
        least=min(x['count'] for x in triple);most=max(x['count'] for x in triple)
        ratio = most/least if least else None
        triples.append(dict(configurations=triple,density_ratio=ratio,accepted=bool(least and 10*most<=11*least)))
    accepted = sorted([x for x in triples if x['accepted']],
                      key=lambda x:x['configurations'][0]['density'])
    selected = accepted[:1]
    if len(accepted)>1:
        low=accepted[0]['configurations'][0]['count'];high=accepted[-1]['configurations'][0]['count']
        if 20*high>=23*low:
            selected.append(accepted[-1])
    short = None
    if selected:
        target = selected[0]['configurations'][0]
        k = max(1,math.floor(target['mean_length']+0.5))
        candidates = [row('short_k_minimizer',dict(k=k,w=w),
                      minimizers(calibration,k,w,canonical=False),calibration) for w in range(2,33)]
        rows.extend(candidates)
        best = nearest(candidates,target['density'],('k','w'))
        ratio = max(best['density'],target['density'])/min(best['density'],target['density'])
        short = dict(configuration=best,target_bpe=target,density_ratio=ratio,
                     matched=ratio<=1.10,rule='lower-density budget; floor(mean+0.5); nearest density, lexicographic ties')
    fields = ['method','k','w','s','t','merges','count','callable_bases','density','mean_length','min_length','max_length']
    with (args.output/'calibration.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    write_json(args.output/'candidate_configurations.json',dict(
        status='CALIBRATION CANDIDATES ONLY; not frozen for final outcomes',
        all_triples=triples,selected_candidates=selected,short_k=short,
        requested_merge_counts=[128,512,2048],actual_merge_counts=actual_counts))
    inputs = [Path(x) for x in ['bpe.py','minimizer.py','syncmer.py','study.py','accessions.txt','research/calibrate_existing.py']] + [fasta]
    write_json(args.output/'receipt.json',dict(command=sys.argv,seconds=time.time()-started,
        reference='NC_045512.2',training_interval=[0,10000],calibration_interval=[10000,15000],
        training_sha256=hashlib.sha256(training.encode()).hexdigest(),
        calibration_sha256=hashlib.sha256(calibration.encode()).hexdigest(),
        input_sha256={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        output_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in args.output.iterdir()}))
    print(json.dumps(dict(status='completed calibration only',actual_merge_counts=actual_counts,
                         accepted=len(accepted),selected=len(selected),short_k=short),indent=2))


if __name__=='__main__':
    main()
