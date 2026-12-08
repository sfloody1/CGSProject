"""Saved-output summaries of complementary endpoints; no experiment or tuning."""
import argparse,csv,collections,json,hashlib
from pathlib import Path
from final_study.statistics import wilson
def main():
 p=argparse.ArgumentParser();p.add_argument('--input',default='outputs/final/recovery/wuhan');p.add_argument('--output',default='outputs/final/supplement');a=p.parse_args()
 out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
 dest=out/'anchor_retention_query_summary.csv'
 if dest.exists():raise FileExistsError(dest)
 rows=[];hashes={}
 for path in sorted(Path(a.input).glob('perquery_*.csv')):
  hashes[str(path)]=hashlib.sha256(path.read_bytes()).hexdigest();groups=collections.defaultdict(list)
  for r in csv.DictReader(path.open()):groups[(r['config_id'],int(r['query_length']),float(r['p']))].append(r)
  for (cfg,L,p),rr in sorted(groups.items()):
   n=len(rr);r=dict(config_id=cfg,query_length=L,p=p,eligible_queries=n)
   for k in ['any_correct','informative','no_seed','no_hit','tied']:
    count=sum(int(x[k]) for x in rr);lo,hi=wilson(count,n)
    r.update({k+'_count':count,k+'_fraction':count/n,k+'_ci_lower':lo,k+'_ci_upper':hi})
   for k in ['baseline_count','content_surviving','selected_surviving']:
    r[k]=sum(int(x[k]) for x in rr)
   r['pooled_content_retention']=r['content_surviving']/r['baseline_count'] if r['baseline_count'] else ''
   r['pooled_selected_retention']=r['selected_surviving']/r['baseline_count'] if r['baseline_count'] else ''
   for k in ['query_density','query_seed_count','correct_coverage','max_uncovered','correct_offset_votes','strongest_incorrect_offset_votes','score_margin']:
    r['mean_'+k]=sum(float(x[k]) for x in rr)/n
   rows.append(r)
 with dest.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 (out/'receipt.json').write_text(json.dumps(dict(status='completed',cells=len(rows),inputs=hashes,output_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),note='Descriptive supplementary endpoints from frozen per-query rows; pooled seed rates are not independent-seed inference.'),indent=2)+'\n')
if __name__=='__main__':main()

