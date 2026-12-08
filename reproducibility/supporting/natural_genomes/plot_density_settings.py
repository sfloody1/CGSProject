"""Plot existing operating settings, not a new or continuous parameter sweep."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
rows=list(csv.DictReader((P/'robustness_relatives.csv').open()))
plt.rcParams.update({'font.size':11,'axes.labelsize':11})
fig,axs=plt.subplots(2,3,figsize=(10,5.4),sharex=True)
for i,(acc,name) in enumerate([('MN996532.2','RaTG13'),('MT121216.1','Pangolin CoV')]):
 for j,(method,title) in enumerate([('minimizer_k21','Minimizer 21'),('open_syncmer','Open syncmer 21'),('closed_syncmer','Closed syncmer 21')]):
  ax=axs[i,j];z=[x for x in rows if x['accession']==acc and x['configuration'].split('_',1)[1]==method]
  for x in z:
   d=float(x['density']);bad=x['matched']=='False'
   ax.scatter(d,float(x['content_pct']),marker='s',s=66,edgecolors='#0072B2',facecolors='none' if bad else '#0072B2',label='Content' if x==z[0] else None)
   ax.scatter(d,float(x['selected_pct']),marker='x',s=50,color='#D55E00',label='Selected' if x==z[0] else None)
  ax.set_title(name+'\n'+title, fontsize=11);ax.grid(alpha=.2);ax.set_xticks([.10,.15,.20]);ax.set_xlim(.09,.215)
  if j==0:ax.set_ylabel('Retention (%)')
  if i==1:ax.set_xlabel('Achieved reference density')
fig.legend(*axs[0,0].get_legend_handles_labels(),loc='lower center',ncol=2,bbox_to_anchor=(.5,-.01));fig.tight_layout(rect=(0,.04,1,1));fig.savefig(P/'density_operating_points.pdf');fig.savefig(P/'density_operating_points.png',dpi=150)
