"""Prospectively freeze and evaluate the complete historical parameter grid.

New whole-genome selections, using final-study forward methods and fixed BPE
prefixes. No training, alignment, recovery, or changes to the frozen main study.
"""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import platform
import shutil
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OWN = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import numpy as np
from final_study.methods import fasta, select
from final_study.natural import (VIEWS, _map_source, alignment_support, read_fasta,
                                seed_status, summarize_status, validate_maps)
from final_study.offsets import CompactIndex, ReferenceFrequencies


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')


def grid():
    configs = []
    for family, label, method, parameter, values, k, prefix in [
        ('minimizer_k21', 'Minimizers', 'minimizer', 'w', [2,3,4,5,6,8,10,12,15,19,25], 21, 'min21_w'),
        ('closed_syncmer', 'Closed syncmers', 'closed_syncmer', 's', range(2,19), 21, 'closed21_s'),
        ('open_syncmer', 'Open syncmers', 'syncmer', 's', range(5,21), 21, 'open21_s'),
        ('bpe', 'BPE', 'bpe', 'merges', [64,128,256,512,1024,2048,4096], None, 'bpe_m'),
        ('minimizer_k5', 'Minimizers k=5', 'minimizer', 'w', [4,5,6,7,8,9,10,12], 5, 'min5_w'),
    ]:
        for value in values:
            cfg = dict(id=prefix+str(value), family=family, historical_method=label,
                       method=method, parameter=parameter, value=value, **{parameter:value})
            if k is not None:
                cfg['k'] = k
            if method == 'syncmer':
                cfg['t'] = (k-value)//2
            configs.append(cfg)
    return configs


def load_model(path):
    model = json.loads(path.read_text())
    return [tuple(pair) for pair in (model['merges'] if isinstance(model, dict) else model)]


def freeze(args):
    manifest = Path(args.manifest)
    if manifest.exists():
        raise FileExistsError('Frozen manifest already exists')
    if Path(args.output).exists():
        raise FileExistsError('Outcomes must not precede prospective freeze')
    protocol_path = ROOT/'config/reproduction_protocol.json'
    protocol = json.loads(protocol_path.read_text())
    original = ROOT.parent/'archive/local_cleanup_2026-12-08/version1_history/version1'
    original_files = [original/'evaluate_matched_density.py', original/'results/calibration.csv']
    configs = grid()
    with original_files[1].open() as handle:
        historical = list(csv.DictReader(handle))
    expected = [(c['historical_method'], c['parameter'], str(c['value'])) for c in configs]
    actual = [(r['method'], r['param'], r['value']) for r in historical]
    if actual != expected:
        raise ValueError('Exact historical CSV setting order/grid does not reconcile')
    sequence_path = ROOT/protocol['cohort_fasta']
    sequences = read_fasta(sequence_path)
    reference = fasta(ROOT/protocol['reference'])
    with (ROOT/protocol['divergence_tsv']).open() as handle:
        metadata = list(csv.DictReader(handle, delimiter='\t'))
    accessions = [r['accession'] for r in metadata]
    if set(accessions) != set(sequences)-{protocol['reference_accession']} or len(accessions)!=17:
        raise ValueError('Cohort grid differs from all 17 original targets')
    if sequences[protocol['reference_accession']] != reference:
        raise ValueError('Reference FASTA differs from cohort')
    old_accessions = {key[4:] for key in historical[0] if key.startswith('rob_')}
    if old_accessions != set(accessions):
        raise ValueError('Historical and corrected target accessions differ')
    inputs = [protocol['reference'], protocol['cohort_fasta'], protocol['divergence_tsv'],
              protocol['bpe_model'], 'final_study/methods.py', 'final_study/natural.py',
              'final_study/offsets.py', 'seed_algorithms/bpe.py', 'seed_algorithms/minimizer.py',
              'seed_algorithms/syncmer.py', 'config/reproduction_protocol.json',
              'outputs/final/calibration/receipt.json']
    maps = []
    for accession in accessions:
        path, receipt = _map_source(accession)
        with np.load(path, allow_pickle=False) as data:
            r2q, _ = validate_maps(reference, sequences[accession], data['ref_to_query'], data['query_to_ref'])
        receipt['aligned_support_bases'] = int(alignment_support(r2q).sum())
        maps.append(receipt)
        inputs.extend([receipt['map_path'], receipt['provenance_receipt']])
    hashes = {name:digest(ROOT/name) for name in sorted(set(inputs))}
    for name, sha in hashes.items():
        if name in protocol['input_hashes'] and protocol['input_hashes'][name]!=sha:
            raise ValueError('Relevant frozen final-study input changed: '+name)
    merges = load_model(ROOT/protocol['bpe_model'])
    for cfg in configs:
        if cfg['method']=='bpe':
            cfg['effective_merges']=min(cfg['merges'],len(merges))
    manifest.parent.mkdir(parents=True, exist_ok=True)
    originals = OWN/'original_sources'
    originals.mkdir(exist_ok=True)
    provenance = []
    for source in original_files:
        dest = originals/source.name
        shutil.copyfile(source,dest)
        provenance.append(dict(original_path=str(source.relative_to(ROOT.parent)),
                               preserved_copy=str(dest.relative_to(OWN)),sha256=digest(source)))
    dump(manifest, dict(version='parameter-sweep-1.0', frozen_utc=datetime.now(timezone.utc).isoformat(),
         status='FROZEN before new parameter-sweep outcomes', configs=configs,
         original_grid_source=provenance, root_base='FINAL_DRAFT',
         reference=protocol['reference'], reference_accession=protocol['reference_accession'],
         cohort_fasta=protocol['cohort_fasta'], divergence_tsv=protocol['divergence_tsv'],
         accessions=accessions, maps=maps, bpe_model=protocol['bpe_model'], learned_merges=len(merges),
         input_hashes=hashes, implementation_sha256=digest(__file__),
         primary_view='aligned_support', views=list(VIEWS), expected_configurations=len(configs),
         expected_target_configuration_pairs=len(configs)*len(accessions),
         conventions=dict(orientation='forward; ACGT-only exact occurrences; invalid bases are boundaries',
             density='all reference selected occurrences divided by full reference length',
             primary_denominator='whole reference seeds inside first-to-last aligned base span, including internal gaps',
             content='whole seed maps consecutively and query text equals forward reference string',
             selected='content survival and exact (mapped query start, text) independently selected in whole target',
             reselection='selected_surviving/content_surviving; undefined ratios NaN',
             frequencies='f_R all overlapping forward full-reference substrings; f_I selected reference index occurrences',
             uniqueness='occurrence-weighted fraction with frequency exactly one; full-reference baseline',
             bpe='prefixes of fixed frozen reference-trained model; requested count retained even above learned count',
             grouping='accessions separate; any group means descriptive equal-accession means',
             matched_selection='none; full grid retained; no outcome-based parameter selection'),
         authority='User explicitly authorized complete original grid with corrected methods; no new training/alignment',
         scope='local bounded empirical extension; not native research certification or manuscript submission'))
    print(json.dumps(dict(manifest=str(manifest),sha256=digest(manifest),configs=len(configs),targets=len(accessions)),indent=2))


def writer(path, fields):
    handle = gzip.open(path,'wt',newline='') if str(path).endswith('.gz') else open(path,'w',newline='')
    output = csv.DictWriter(handle,fieldnames=fields)
    output.writeheader()
    return handle,output


def run(args):
    started = time.perf_counter()
    manifest_path, out = Path(args.manifest), Path(args.output)
    manifest = json.loads(manifest_path.read_text())
    if digest(__file__)!=manifest['implementation_sha256']:
        raise ValueError('Implementation changed since prospective freeze')
    for name, expected in manifest['input_hashes'].items():
        if digest(ROOT/name)!=expected:
            raise ValueError('Input changed since prospective freeze: '+name)
    if out.exists():
        raise FileExistsError('Refusing to overwrite any prior outcomes')
    out.mkdir(parents=True)
    sequences = read_fasta(ROOT/manifest['cohort_fasta'])
    reference = fasta(ROOT/manifest['reference'])
    with (ROOT/manifest['divergence_tsv']).open() as handle:
        labels = {r['accession']:r['label'] for r in csv.DictReader(handle,delimiter='\t')}
    merges = load_model(ROOT/manifest['bpe_model'])
    maps = {}
    for entry in manifest['maps']:
        with np.load(ROOT/entry['map_path'],allow_pickle=False) as data:
            maps[entry['accession']] = (data['ref_to_query'].copy(),data['query_to_ref'].copy())
    freq = ReferenceFrequencies(reference)
    ref_fields = ['config_id','reference_start','seed_length','text','f_R','f_I']
    query_fields = ['config_id','accession','query_start','seed_length','text']
    status_fields = ['config_id','accession','reference_start','seed_length','text','query_start',
                     'content_surviving','selected_surviving','aligned_support','outside_gap32','f_R','f_I']
    handles = []
    totals = dict(reference_occurrences=0, query_occurrences=0, status_records=0)
    metrics, summaries = [], []
    try:
        rh,rw = writer(out/'reference_seeds.csv.gz',ref_fields); handles.append(rh)
        qh,qw = writer(out/'query_seeds.csv.gz',query_fields); handles.append(qh)
        sh,sw = writer(out/'seed_status.csv.gz',status_fields); handles.append(sh)
        for cfg in manifest['configs']:
            model = merges[:cfg['merges']] if cfg['method']=='bpe' else ()
            baseline = select(reference,cfg,model)
            index = CompactIndex(reference,baseline,freq)
            reference_rows = [dict(config_id=cfg['id'], reference_start=p, seed_length=len(text), text=text,
                                   f_R=index.frequency(text),f_I=index.index_frequency(text)) for p,text in baseline]
            rw.writerows(reference_rows)
            totals['reference_occurrences'] += len(reference_rows)
            gaps = np.diff([p for p,_ in baseline])
            metric = dict(config_id=cfg['id'],family=cfg['family'],method=cfg['method'],parameter=cfg['parameter'],
                          value=cfg['value'],k=cfg.get('k',''),t=cfg.get('t',''),
                          effective_merges=len(model) if cfg['method']=='bpe' else '',
                          reference_length=len(reference),selected_count=len(baseline),
                          density=len(baseline)/len(reference), mean_len=float(np.mean([len(t) for _,t in baseline])),
                          gap_cv=float(gaps.std()/gaps.mean()),max_gap=int(gaps.max()),
                          full_reference_unique_count=sum(r['f_R']==1 for r in reference_rows),
                          selected_index_unique_count=sum(r['f_I']==1 for r in reference_rows),
                          full_reference_uniqueness=sum(r['f_R']==1 for r in reference_rows)/len(baseline),
                          selected_index_uniqueness=sum(r['f_I']==1 for r in reference_rows)/len(baseline),
                          mean_f_R=float(np.mean([r['f_R'] for r in reference_rows])),
                          mean_f_I=float(np.mean([r['f_I'] for r in reference_rows])))
            metrics.append(metric)
            for accession in manifest['accessions']:
                query = sequences[accession]
                selected = select(query,cfg,model)
                qw.writerows(dict(config_id=cfg['id'],accession=accession,query_start=p,seed_length=len(text),text=text)
                             for p,text in selected)
                totals['query_occurrences'] += len(selected)
                r2q,q2r = maps[accession]
                status = seed_status(reference,query,baseline,selected,r2q,q2r,index)
                sw.writerows(dict(config_id=cfg['id'],accession=accession,**row) for row in status)
                totals['status_records'] += len(status)
                for view in manifest['views']:
                    summaries.append(dict(config_id=cfg['id'],family=cfg['family'],method=cfg['method'],
                        parameter=cfg['parameter'],value=cfg['value'],accession=accession,label=labels[accession],
                        view=view,**summarize_status(status,view)))
            print(f"{len(metrics)}/{len(manifest['configs'])} {cfg['id']} density={metric['density']:.9f}",flush=True)
        for name, rows in [('reference_metrics.csv',metrics),('retention.csv',summaries)]:
            handle,w = writer(out/name,list(rows[0])); w.writerows(rows); handle.close()
    finally:
        for handle in handles:
            handle.close()
    expected = manifest['expected_target_configuration_pairs']*len(manifest['views'])
    if len(summaries)!=expected:
        raise AssertionError('Incomplete target grid')
    dump(out/'receipt.json',dict(status='COMPLETE',native_certification='NOT_RUN; bounded local route',
         started_from_manifest_sha256=digest(manifest_path),implementation_sha256=digest(__file__),
         completed_utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.perf_counter()-started,
         interpreter=sys.executable,python=sys.version,numpy=np.__version__,platform=platform.platform(),
         argv=sys.argv,cwd=str(Path.cwd()),configurations=len(metrics),targets=len(manifest['accessions']),
         retention_rows=len(summaries),**totals,
         output_hashes={p.name:digest(p) for p in sorted(out.iterdir()) if p.is_file()},
         evidence_scope='New parameter-grid selections and full-span natural survival from fixed model/maps; no training replication',
         limitations='Alignment-conditioned conservation, no independent homology truth; cohort descriptive; same implementation as final study'))
    print('COMPLETE',json.dumps(totals),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',choices=['freeze','run'])
    p.add_argument('--manifest',default=str(OWN/'grid_manifest.json'))
    p.add_argument('--output',default=str(OWN/'results'))
    args=p.parse_args()
    (freeze if args.stage=='freeze' else run)(args)
