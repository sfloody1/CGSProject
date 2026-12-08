from pathlib import Path
import csv, argparse
R=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path(__file__).resolve().parent);a=p.parse_args();O=a.output;O.mkdir(parents=True,exist_ok=True)
z=list(csv.DictReader((R/'supporting/natural_genomes/robustness_relatives.csv').open()))
methods=['minimizer_k21','open_syncmer','closed_syncmer'];accessions=sorted(set(x['accession'] for x in z),key=lambda a:next(float(x['divergence_pct']) for x in z if x['accession']==a))
s=[r'\begin{tabular}{lrrrr}',r'\toprule Genome & Div. (\%) & Minimizer & Open & Closed\\']
for b,name in [('near021','0.21 (matched)'),('near018','0.18 (matched)'),('near010','0.10 (unmatched)')]:
 s += [r'\midrule',r'\multicolumn{5}{l}{\textbf{Target '+name+r'}}\\']
 dens=[next(float(x['density']) for x in z if x['configuration']==b+'_'+m) for m in methods]
 s += [r'\multicolumn{5}{l}{Achieved densities: '+', '.join(f'{d:.5f}' for d in dens)+r'}\\']
 for a in accessions:
  x=next(x for x in z if x['accession']==a and x['configuration']==b+'_'+methods[0]);s.append(x['genome'].replace(' (bat)','')+f" & {float(x['divergence_pct']):.2f}"+''.join(' & '+f"{float(next(t['selected_pct'] for t in z if t['accession']==a and t['configuration']==b+'_'+m))/100:.3f}" for m in methods)+r'\\')
s += [r'\bottomrule\end{tabular}'];(O/'robustness_table.tex').write_text('\n'.join(s)+'\n')
