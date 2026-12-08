"""Reference-adapted calibration preserving V1 targets and BPE training.
No query outcome is used; full-reference density is the calibration objective.
"""
from pathlib import Path
import hashlib,json,time,csv
import numpy as np
from final_study.methods import train,select
from final_study.run import ROOT,dump


def cohort(path):
 out={};name=None
 for line in Path(path).read_text().splitlines():
  if line.startswith('>'):name=line[1:].split()[0];out[name]=''
  elif line.strip():out[name]+=line.strip().upper().replace('U','T')
 return out

def main():
 out=ROOT/'outputs/final/calibration';out.mkdir(parents=True,exist_ok=True)
 if (out/'configs.json').exists():raise FileExistsError('Preserve existing calibration')
 ref=cohort(ROOT/'covid_genomes/ncbi_dataset/data/genomic.fna')['NC_045512.2'];n=len(ref)
 data=ROOT/'outputs/final/data';data.mkdir(parents=True,exist_ok=True)
 (data/'reference.fasta').write_text('>NC_045512.2 Wuhan-Hu-1\n'+ref+'\n')
 start=time.perf_counter();allmerges=train([ref],4096);merges=allmerges[:1024]
 # T/U normalization preserves alphabet ordering and the original pair tie order.
 dump(out/'all_learned_merges.json',allmerges);dump(out/'bpe_merges.json',merges)
 mh=hashlib.sha256(json.dumps(merges).encode()).hexdigest();dump(out/(mh+'.json'),merges)
 rows=[]
 for k in [5,7,9,11,21]:
  for w in range(2,33):
   cfg=dict(method='minimizer',k=k,w=w);seeds=select(ref,cfg)
   rows.append(dict(**cfg,density=len(seeds)/n,seed_count=len(seeds),mean_length=k))
 for method,ss in [('syncmer',range(5,21)),('closed_syncmer',range(2,19))]:
  for s in ss:
   cfg=dict(method=method,k=21,s=s,t=(21-s)//2 if method=='syncmer' else 0);seeds=select(ref,cfg)
   rows.append(dict(**cfg,density=len(seeds)/n,seed_count=len(seeds),mean_length=21))
 cfg=dict(method='bpe',merges=len(merges),requested_merges=1024,model_hash=mh,training='reference_adapted')
 seeds=select(ref,cfg,merges);bpe=dict(**cfg,density=len(seeds)/n,seed_count=len(seeds),mean_length=np.mean([len(s) for _,s in seeds]))
 rows.append(bpe);configs=[];budgets=[]
 for target,budget in [(.21,'near021'),(.18,'near018'),(.10,'near010')]:
  chosen=[]
  methods=[('minimizer',k) for k in ([5,7,9,11,21] if budget=='near021' else [21])]+[('syncmer',21),('closed_syncmer',21)]
  # Match the achieved BPE density for the joint downstream comparison; the
  # lower-density fixed-21 comparisons retain V1's nominal targets.
  objective=bpe['density'] if budget=='near021' else target
  for method,k in methods:
   options=[r for r in rows if r['method']==method and r.get('k')==k]
   best=min(options,key=lambda r:(abs(np.log(r['density']/objective)),r.get('w',0),r.get('s',0)))
   chosen.append(best)
  if budget=='near021':chosen.append(bpe)
  ratio=max(r['density'] for r in chosen)/min(r['density'] for r in chosen)
  accepted=ratio<=1.10 and all(abs(r['density']/target-1)<=.10 for r in chosen)
  nearest_ratio=ratio
  # Independent nearest choices can miss an achievable joint match. Search
  # density intervals, using density alone, without relaxing either tolerance.
  if not accepted:
   pools=[[r for r in rows if r['method']==method and r.get('k')==k and abs(r['density']/target-1)<=.10] for method,k in methods]
   if budget=='near021':pools.append([bpe])
   options=[]
   for lower in sorted({r['density'] for pool in pools for r in pool}):
    within=[[r for r in pool if lower<=r['density']<=1.10*lower+1e-15] for pool in pools]
    if all(within):
     solution=[min(pool,key=lambda r:(abs(np.log(r['density']/objective)),r.get('w',0),r.get('s',0))) for pool in within]
     loss=sum(abs(np.log(r['density']/objective)) for r in solution)
     options.append((loss,lower,solution))
   if options:
    chosen=min(options,key=lambda x:(x[0],x[1]))[2]
    ratio=max(r['density'] for r in chosen)/min(r['density'] for r in chosen)
    accepted=ratio<=1.10+1e-14
  for c in chosen:
   name={'syncmer':'open_syncmer','closed_syncmer':'closed_syncmer','bpe':'bpe'}.get(c['method'],'minimizer_k'+str(c.get('k')))
   configs.append(dict(c,id=budget+'_'+name,budget=budget,primary=budget=='near021',target=target,matched=accepted))
  budgets.append(dict(budget=budget,target=target,density_objective=objective,max_min_ratio=ratio,accepted=accepted,
                      initial_independent_nearest_ratio=nearest_ratio,
                      min_density=min(r['density'] for r in chosen),max_density=max(r['density'] for r in chosen)))
 dump(out/'all_calibration.json',rows);dump(out/'configs.json',configs)
 dump(out/'receipt.json',dict(reference='outputs/final/data/reference.fasta',calibration_region=[0,n],evaluation_region=[0,n],
      training_region=[0,n],training='complete indexed reference',learned_merges=len(allmerges),used_merges=len(merges),
      full_reference_sha256=hashlib.sha256(ref.encode()).hexdigest(),merge_hash=mh,orientation='forward',budgets=budgets,
      tolerance='each within10%nominaltarget and max/min<=1.10; failed groups reported unmatched',elapsed_seconds=time.perf_counter()-start,
      outcomes_used=False))
 print(json.dumps(budgets),flush=True)
 print('BPE',len(allmerges),len(merges),bpe['density'],bpe['mean_length'],flush=True)
 print([(c['id'],c['density'],c.get('w'),c.get('s'),c.get('t')) for c in configs],flush=True)
if __name__=='__main__':main()
