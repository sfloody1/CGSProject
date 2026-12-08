"""Reproduction checks only; never alters frozen science or outcome files."""
import argparse,csv,gzip,hashlib,json,shutil,tempfile
from pathlib import Path
from final_study.run import ROOT
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def logical(path):
    path=Path(path)
    return hashlib.sha256(gzip.decompress(path.read_bytes()) if path.suffix=='.gz' else path.read_bytes()).hexdigest()
def check(reproduction):
    out=Path(reproduction); rows=[]
    expected=ROOT/'outputs/final'
    for group,pattern in [('recovery/wuhan','perquery_*.csv'),('recovery/wuhan','lengths_*.csv'),
                          ('statistics','*.csv'),('representation/wuhan','*.csv'),('natural','*.csv'),
                          ('natural','map_seed_status.csv.gz')]:
        for original in sorted((expected/group).glob(pattern)):
            other=out/group/original.name
            rows.append(dict(path=str(original.relative_to(expected)),present=other.is_file(),
                             logical_sha256=logical(original),
                             identical=other.is_file() and logical(original)==logical(other)))
    ok=bool(rows) and all(x['identical'] for x in rows)
    result=dict(status='PASS' if ok else 'FAIL',checks=rows,
                exclusions='Execution times, absolute paths, PDF creation dates and run receipts are not expected to be identical.')
    (out/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(status=result['status'],checks=len(rows))))
    if not ok:raise SystemExit(1)
def recalibrate(destination):
    destination=Path(destination).resolve()
    if destination.exists():raise FileExistsError('Choose a fresh calibration directory')
    destination.mkdir(parents=True)
    from final_study import calibrate
    target=destination/'covid_genomes/ncbi_dataset/data/genomic.fna';target.parent.mkdir(parents=True)
    shutil.copy2(ROOT/'covid_genomes/ncbi_dataset/data/genomic.fna',target)
    # Use the exact frozen calibration implementation with a disposable root.
    calibrate.ROOT=destination
    calibrate.main()
    keys=['configs.json','all_calibration.json','all_learned_merges.json','bpe_merges.json']
    rows=[dict(file=k,identical=sha(destination/'outputs/final/calibration'/k)==sha(ROOT/'outputs/final/calibration'/k)) for k in keys]
    result=dict(status='PASS' if all(r['identical'] for r in rows) else 'FAIL',checks=rows,
                note='Receipt timings differ and are excluded; model/parameters/densities must match exactly.')
    (destination/'verification.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
    if result['status']!='PASS':raise SystemExit(1)
if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--reproduction');g.add_argument('--calibration-output')
    a=p.parse_args()
    if a.reproduction:check(a.reproduction)
    else:recalibrate(a.calibration_output)

