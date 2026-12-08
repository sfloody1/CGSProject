"""Bounded parallel orchestration; no scientific scoring or result modification."""
import argparse,concurrent.futures,datetime,json,subprocess,sys,time
from pathlib import Path
from final_study.run import ROOT,read,dump,digest

def main():
 p=argparse.ArgumentParser();p.add_argument('--context',required=True);p.add_argument('--jobs',type=int,default=1);p.add_argument('--output',required=True);a=p.parse_args()
 protocol=ROOT/'config/reproduction_protocol.json';cfgs=read(protocol)['contexts'][a.context]['config_ids']
 out=ROOT/a.output;out.mkdir(parents=True,exist_ok=True);logs=out/'logs';logs.mkdir(exist_ok=True)
 def worker(cfg):
  cmd=[sys.executable,'-m','final_study.run','run','--protocol',str(protocol),'--context',a.context,'--config',cfg,'--output',str(out)]
  start=time.perf_counter();stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
  print('START',a.context,cfg,stamp,flush=True)
  with (logs/(cfg+'.log')).open('w') as f:
   result=subprocess.run(cmd,cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,timeout=3600)
  row=dict(config_id=cfg,command=cmd,started_utc=stamp,elapsed_seconds=time.perf_counter()-start,exit_code=result.returncode)
  print('END',a.context,cfg,row['exit_code'],round(row['elapsed_seconds'],1),flush=True)
  return row
 with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:rows=list(pool.map(worker,cfgs))
 dump(out/'batch_receipt.json',dict(context=a.context,protocol_sha256=digest(protocol),jobs=a.jobs,runs=rows,completed=all(r['exit_code']==0 for r in rows)))
 if not all(r['exit_code']==0 for r in rows):raise SystemExit(1)
if __name__=='__main__':main()
