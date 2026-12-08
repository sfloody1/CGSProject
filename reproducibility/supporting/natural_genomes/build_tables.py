"""Read-only summaries of frozen natural-genome outcomes; no selectors/alignment runs."""
from pathlib import Path
import csv,json,hashlib
R=Path(__file__).resolve().parents[2];O=Path(__file__).resolve().parent
inputs={}
def read(p):
 f=R/p;inputs[p]=hashlib.sha256(f.read_bytes()).hexdigest();return list(csv.DictReader(f.open()))
def write(name,rows):
 with (O/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
rs=[x for x in read('outputs/final/natural/retention.csv') if x['view']=='aligned_support'];cov={x['accession']:x for x in read('outputs/final/natural/coverage.csv')};bins=[x for x in read('outputs/final/natural/map_bins.csv') if x['view']=='aligned_support']
cf=R/'outputs/final/calibration/configs.json';inputs[str(cf.relative_to(R))]=hashlib.sha256(cf.read_bytes()).hexdigest();cfg={x['id']:x for x in json.loads(cf.read_text())}
close={a for a,x in cov.items() if x['label'] in ['Alpha','Beta','Delta','Omicron']};far=sorted(set(cov)-close,key=lambda a:float(cov[a]['divergence']));methods=['minimizer_k21','open_syncmer','closed_syncmer']
get=lambda a,b,m:next(x for x in rs if x['accession']==a and x['config_id']==b+'_'+m)
out=[]
for x in rs:
 c=cfg[x['config_id']];n=int(x['baseline_count']);co=int(x['content_surviving']);sel=int(x['selected_surviving']);assert 0<=sel<=co<=n
 assert abs(co/n-float(x['content_retention']))<1e-12 and abs(sel/n-float(x['selected_retention']))<1e-12
 out.append(dict(accession=x['accession'],genome=x['label'],cohort='variant' if x['accession'] in close else 'relative',divergence_pct=100*float(cov[x['accession']]['divergence']),configuration=x['config_id'],density=c['density'],target=c['target'],matched=c['matched'],baseline=n,content=co,selected=sel,content_pct=100*co/n,selected_pct=100*sel/n,reselection_pct=100*sel/co if co else 'undefined'))
write('all_accessions_retention.csv',out)
write('robustness_relatives.csv',[x for x in out if x['cohort']=='relative' and x['configuration'].split('_',1)[1] in methods])
variants=[]
for m in methods+['bpe','minimizer_k5']:
 z=[x for x in out if x['cohort']=='variant' and x['configuration']=='near021_'+m]
 variants.append(dict(method=m,accessions=len(z),content_min=min(x['content_pct'] for x in z),content_max=max(x['content_pct'] for x in z),selected_min=min(x['selected_pct'] for x in z),selected_max=max(x['selected_pct'] for x in z)))
write('variant_ranges.csv',variants)
spatial=[]
for a in ['PZ765866.1','MN996532.2']:
 for m in methods+['bpe','minimizer_k5']:
  z=[x for x in bins if x['accession']==a and x['config_id']=='near021_'+m];g=get(a,'near021',m)
  for field in ['baseline_count','content_surviving','selected_surviving']:assert sum(int(x[field]) for x in z)==int(g[field])
  x=next(x for x in z if int(x['bin_start'])==22500);n=int(x['baseline_count']);lost=n-int(x['selected_surviving'])
  spatial.append(dict(accession=a,method=m,bin_start=22500,bin_end=23000,baseline=n,lost=lost,loss_pct=100*lost/n,genome_loss_pct=100*(1-float(g['selected_retention'])),bins_over_20pct_loss=sum(float(q['selected_loss'])>.2 for q in z if int(q['baseline_count'])),evaluated_bins=sum(int(q['baseline_count'])>0 for q in z)))
write('spatial_comparison.csv',spatial)
# Tables distinguish content/selection; achieved density and acceptance explicit.
tex=[r'\documentclass[11pt,letterpaper]{article}',r'\usepackage[margin=1in]{geometry}',r'\usepackage[T1]{fontenc}',r'\usepackage{lmodern,booktabs,longtable}',r'\begin{document}',r'\section*{Natural-genome supporting tables}',r'All values derive from unchanged frozen outcomes. Coordinates are zero-based, half-open; retention uses eligible baseline seeds entirely within aligned support. Divergence includes aligned substitutions and internal indels, not a simulated substitution probability. C/S denotes content/selected survival (percent).']
for num,b in enumerate(['near018','near010','near021'],1):
 tex += [r'\subsection*{Table S1'+chr(96+num)+'. Six divergent relatives: target '+str(cfg[b+'_minimizer_k21']['target'])+'}', 'Matched group.' if b!='near010' else r'\textbf{UNMATCHED:} maximum/minimum density ratio 1.123 exceeds 1.10; closed-syncmer density also exceeds the target tolerance. These are separate operating settings, not an accepted density-matched comparison.',r'\begin{center}\begin{tabular}{lrrrr}\toprule',r'Genome & Div. (\%) & Min. C/S & Open C/S & Closed C/S\\\midrule']
 for a in far:
  label=cov[a]['label'].replace(' (bat)','');vals=[get(a,b,m) for m in methods];tex.append(label+f" & {100*float(cov[a]['divergence']):.2f}"+''.join(f" & {100*float(x['content_retention']):.2f}/{100*float(x['selected_retention']):.2f}" for x in vals)+r'\\')
 tex += [r'\bottomrule\end{tabular}\end{center}', 'Achieved reference densities (minimizer/open/closed): '+', '.join(f"{cfg[b+'_'+m]['density']:.5f}" for m in methods)+'. Parameters: '+', '.join((f"$w={cfg[b+'_'+m]['w']}$" if m=='minimizer_k21' else f"$s={cfg[b+'_'+m]['s']}$"+(f", $t={cfg[b+'_'+m]['t']}$" if m=='open_syncmer' else '')) for m in methods)+'. All use $k=21$.']
 if b!='near021':tex.append(r'\clearpage')
tex += [r'\clearpage\subsection*{Table S2. Eleven SARS-CoV-2 variant accessions}',r'At target 0.21, the alignment-derived divergence range is 0.1478--0.3693\%. Ranges below span accessions; they are not uncertainty intervals.',r'\begin{center}\begin{tabular}{lrr}\toprule Method & Content (\%) & Selected (\%)\\\midrule']
for x in variants:tex.append(x['method'].replace('_',r'\_')+f" & {x['content_min']:.2f}--{x['content_max']:.2f} & {x['selected_min']:.2f}--{x['selected_max']:.2f}"+r'\\')
tex += [r'\bottomrule\end{tabular}\end{center}',r'\subsection*{Table S2b. Accession-level selected retention}',r'All values are percentages at target 0.21; the CSV companion also supplies content counts and exact denominators.',r'\begin{center}\begin{tabular}{llrrrrrr}\toprule Accession & Label & Div. & Min21 & Open & Closed & BPE & Min5\\\midrule']
for a in sorted(close):
 tex.append(a+' & '+cov[a]['label']+f" & {100*float(cov[a]['divergence']):.3f}"+''.join(f" & {100*float(get(a,'near021',m)['selected_retention']):.2f}" for m in methods+['bpe','minimizer_k5'])+r'\\')
tex += [r'\bottomrule\end{tabular}\end{center}',r'\clearpage\subsection*{Table S3. Local versus genome-wide selected-seed loss}',r'The interval [22,500,23,000) is a descriptive high-loss bin selected after inspecting the maps, not a prespecified regional hypothesis. Each ratio is lost/eligible seeds; whole-genome loss is percent. Seeds are assigned by start even when they extend beyond a bin.',r'\begin{center}\begin{tabular}{llrr}\toprule Genome & Method & Local loss & Genome loss (\%)\\\midrule']
for x in spatial:tex.append(('Omicron' if x['accession']=='PZ765866.1' else 'RaTG13')+' & '+x['method'].replace('_',r'\_')+f" & {x['lost']}/{x['baseline']} & {x['genome_loss_pct']:.2f}"+r'\\')
tex += [r'\bottomrule\end{tabular}\end{center}',r'CSV companions retain all accessions, exact numerators/denominators, achieved densities, and configuration identities. Spatial sums reconcile with whole-genome retention. No new alignment, seed selection, or experiment was run.',r'\end{document}']
(O/'natural_genome_tables.tex').write_text('\n'.join(tex)+'\n')
summary=dict(variant_divergence_pct=[min(float(cov[a]['divergence'])*100 for a in close),max(float(cov[a]['divergence'])*100 for a in close)],variant_selected_spread_pp=[min(100*(max(float(get(a,'near021',m)['selected_retention']) for m in methods)-min(float(get(a,'near021',m)['selected_retention']) for m in methods)) for a in close),max(100*(max(float(get(a,'near021',m)['selected_retention']) for m in methods)-min(float(get(a,'near021',m)['selected_retention']) for m in methods)) for a in close)],variants=variants,spatial=spatial,input_sha256=inputs,source_rows=len(rs),status='saved-data summaries; not new experiments')
(O/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary)[:1400])
