"""CLI for calibration pilots and frozen paired source-recovery evaluation."""
from pathlib import Path
import argparse,collections,csv,gc,hashlib,json,platform,resource,time
import numpy as np
from final_study.methods import fasta,select
from final_study.offsets import CompactIndex,ReferenceFrequencies,CATEGORIES
from final_study.queries import make_families,instance,save_families
from experiment_core import retention

ROOT=Path(__file__).resolve().parents[1]
def read(p):return json.loads(Path(p).read_text())
def dump(p,o):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(o,indent=2,sort_keys=True)+'\n')
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def get_model(cal,cfg):return [tuple(pair) for pair in read(Path(cal)/(cfg['model_hash']+'.json'))] if cfg['method']=='bpe' else []
def write_rows(p,rows):
 rows=list(rows)
 if not rows:return
 with Path(p).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def load_index(ref,cfg,cal,cache):
 cache=Path(cache);cache.mkdir(parents=True,exist_ok=True)
 # Bind cache to the actual selector implementation and merge model, not just
 # a method label. Old pilot caches remain historical and are not reused after
 # substantive selector changes.
 selector_files=[ROOT/'final_study/methods.py']+[ROOT/'seed_algorithms'/name for name in ['minimizer.py','syncmer.py','bpe.py']]
 model=get_model(cal,cfg)
 identity=dict(config=cfg,reference=hashlib.sha256(ref.encode()).hexdigest(),
               selector_hashes={p.name:digest(p) for p in selector_files},model=model)
 key=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
 dest=cache/(key+'.idx')
 start=time.perf_counter()
 if dest.exists(): index=CompactIndex.load(dest,ref)
 else:
  seeds=select(ref,cfg,model);index=CompactIndex(ref,seeds);del seeds;gc.collect();index.save(dest)
 # Variable token lengths are grouped to prevent the bounded cache thrashing.
 if cfg['method']=='bpe':
  for text in sorted(index.positions,key=lambda s:(len(s),s)):index.frequency(text)
 return index,dict(index_bytes=dest.stat().st_size,index_path=str(dest.relative_to(ROOT)),
                   index_sha256=digest(dest),index_build_or_load_seconds=time.perf_counter()-start)

def one_query(ref,index,cfg,model,family,length,p,context,baseline_seeds=None):
 query,events=instance(family,length,p);start=family['source_start'];source=family['source'][:length]
 seeds=select(query,cfg,model)
 rank=index.evaluate(seeds,length)
 row=rank.score(start);del rank
 phi=np.arange(start,start+length,dtype=np.int64)
 row.update(index.anchor_metrics(query,seeds,phi))
 baseline=select(source,cfg,model) if baseline_seeds is None else baseline_seeds
 keep,bylength=retention(source,query,baseline,seeds,phi,offset=start)
 row.update(keep)
 row.update(context=context,config_id=cfg['id'],budget=cfg['budget'],method=cfg['method'],
            training_regime=cfg.get('training',''),family_id=family['family_id'],p=p,
            source_start=start,event_count=len(events),realized_substitution_fraction=len(events)/length,
            query_density=len(seeds)/length,baseline_mean_length=float(np.mean([len(s) for _,s in baseline])) if baseline else None,
            expected_content=sum((1-p)**len(s) for _,s in baseline)/len(baseline) if baseline else None)
 for b in bylength:b.update(context=context,config_id=cfg['id'],family_id=family['family_id'],query_length=length,p=p,expected_count=b['baseline_count']*(1-p)**b['length'])
 if row['selected_surviving']>row['content_surviving']:raise AssertionError('Retention invariant')
 return row,bylength

def pilot(args):
 ref=fasta(args.reference);cal=Path(args.calibration);cfgs=read(cal/'configs.json');receipt=read(cal/'receipt.json')
 chosen=[c for c in cfgs if c['primary']]
 if not chosen:raise ValueError('No accepted configurations for pilot')
 out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
 families=make_families(ref,[10000,15000],args.families,824701,max_length=250)
 save_families(out/'pilot_families.jsonl',families);rows=[]
 for cfg in chosen:
  print('PILOT build',args.context,cfg['id'],flush=True)
  index,meta=load_index(ref,cfg,cal,ROOT/'outputs/final/indexes'/args.context)
  model=get_model(cal,cfg)
  # Warm frequency structures are represented in index timing/query receipt.
  for family in families:
   for length in [50,150,250]:
    start=time.perf_counter();row,_=one_query(ref,index,cfg,model,family,length,.2,args.context)
    rows.append(dict(config_id=cfg['id'],query_length=length,family_id=family['family_id'],seconds=time.perf_counter()-start,
                     hit_pairs=row['hit_pairs'],raw_candidate_offsets=row['raw_candidate_offsets'],feasible_candidate_offsets=row['feasible_candidate_offsets'],
                     peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,**meta))
  write_rows(out/'pilot.csv',rows)
  print('PILOT done',cfg['id'],'meanseconds',np.mean([r['seconds'] for r in rows if r['config_id']==cfg['id']]),flush=True)
  del index;gc.collect()
 dump(out/'receipt.json',dict(context=args.context,calibration_only=True,n_families=args.families,configs=[c['id'] for c in chosen],rows=len(rows),status='completed'))

def run(args):
 protocol_path=Path(args.protocol);protocol=read(protocol_path)
 for path,h in protocol['input_hashes'].items():
  if digest(ROOT/path)!=h:raise ValueError('Frozen input changed: '+path)
 ctx=protocol['contexts'][args.context];ref=fasta(ROOT/ctx['reference']);cal=ROOT/ctx['calibration']
 configs=read(cal/'configs.json');configs=[c for c in configs if c['id'] in ctx['config_ids']]
 if {c['id'] for c in configs}!=set(ctx['config_ids']):raise ValueError('Protocol configuration missing from calibration')
 if args.config:
  if args.config not in ctx['config_ids']:raise ValueError('Unknown requested configuration')
  configs=[c for c in configs if c['id']==args.config]
 out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
 families=[json.loads(line) for line in (ROOT/ctx['families_path']).read_text().splitlines()]
 expected_families=len(families)
 if args.limit is not None:
  if not 0<args.limit<=expected_families:raise ValueError('Invalid diagnostic family limit')
  families=families[:args.limit]
 for cfg in configs:
  dest=out/('perquery_'+cfg['id']+'.csv')
  if dest.exists():raise FileExistsError('Refusing to overwrite results: '+str(dest))
  started=time.perf_counter();index,im=load_index(ref,cfg,cal,ROOT/'outputs/final/indexes'/args.context);model=get_model(cal,cfg)
  print('FINAL start',args.context,cfg['id'],len(families),flush=True)
  bylength=collections.defaultdict(lambda:collections.Counter())
  rows=0
  with dest.open('w',newline='') as f:
   writer=None
   for family in families:
    for length in ctx['query_lengths']:
     baseline=select(family['source'][:length],cfg,model)
     for p in ctx['substitution_rates']:
      row,lr=one_query(ref,index,cfg,model,family,length,p,args.context,baseline)
      if writer is None:writer=csv.DictWriter(f,fieldnames=list(row));writer.writeheader()
      writer.writerow(row);rows+=1
      for b in lr:
       key=(length,p,b['length'])
       for field in ['baseline_count','content_surviving','selected_surviving','expected_count']:
        bylength[key][field]+=b[field]
    if (family['family_id']+1)%100==0:print('PROGRESS',args.context,cfg['id'],family['family_id']+1,flush=True);f.flush()
  lengthrows=[dict(context=args.context,config_id=cfg['id'],query_length=k[0],p=k[1],seed_length=k[2],**v) for k,v in sorted(bylength.items())]
  write_rows(out/('lengths_'+cfg['id']+'.csv'),lengthrows)
  dump(out/('receipt_'+cfg['id']+'.json'),dict(context=args.context,config=cfg,protocol_sha256=digest(protocol_path),
       rows=rows,query_families=len(families),elapsed_seconds=time.perf_counter()-started,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
       output_sha256=digest(dest),expected_families=expected_families,
       expected_rows=expected_families*len(ctx['query_lengths'])*len(ctx['substitution_rates']),
       **im,status='diagnostic_subset' if len(families)<expected_families else 'completed'))
  print('FINAL done',args.context,cfg['id'],rows,time.perf_counter()-started,flush=True)
  del index;gc.collect()

if __name__=='__main__':
 p=argparse.ArgumentParser();sp=p.add_subparsers(dest='stage',required=True)
 q=sp.add_parser('pilot');q.add_argument('--reference',required=True);q.add_argument('--calibration',required=True);q.add_argument('--context',required=True);q.add_argument('--output',required=True);q.add_argument('--families',type=int,default=3)
 q=sp.add_parser('run');q.add_argument('--protocol',required=True);q.add_argument('--context',required=True);q.add_argument('--output',required=True);q.add_argument('--config');q.add_argument('--limit',type=int)
 a=p.parse_args();globals()[a.stage](a)
