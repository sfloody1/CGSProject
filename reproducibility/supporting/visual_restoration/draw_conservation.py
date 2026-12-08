"""All seventeen genomes, without averaging or representative selection."""
from pathlib import Path
import csv,json,hashlib,sys,argparse
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
R=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser();p.add_argument('--output',default=str(Path(__file__).resolve().parent));a=p.parse_args();O=Path(a.output);O.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(R))
from final_study.figures import STYLE,NAT_IDS,handle
source=R/'supporting/natural_genomes/all_accessions_retention.csv';rows=list(csv.DictReader(source.open()));rows=[x for x in rows if x['configuration'] in NAT_IDS]
order=sorted(set(x['accession'] for x in rows),key=lambda a:next(float(x['divergence_pct']) for x in rows if x['accession']==a))
labels=[];key=[]
for acc in order:
 x=next(x for x in rows if x['accession']==acc);name=x['genome'].replace(' (bat)','').replace('Pangolin CoV','Pangolin')
 labels.append(name+' '+acc+'  '+f"{float(x['divergence_pct']):.3f}%")
 key.append(dict(accession=acc,label=name,divergence_pct=x['divergence_pct']))
with (O/'accession_label_key.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(key[0]));w.writeheader();w.writerows(key)
plt.rcParams.update({'font.size':11})
fig,axs=plt.subplots(1,2,figsize=(6.5,5.1),sharey=True)
for ax,metric,title in zip(axs,['content_pct','selected_pct'],['A  Content','B  Selected']):
 for method in NAT_IDS:
  vals=[next(float(x[metric])/100 for x in rows if x['accession']==acc and x['configuration']==method) for acc in order]
  st=STYLE[method];ax.plot(vals,range(17),color=st['color'],marker=st['marker'],markersize=4,linewidth=.6,label=st['label'])
 ax.axhline(10.5,color='gray',linestyle=':',linewidth=.8);ax.set_xlim(-.03,1.04);ax.set_xticks([0,.5,1]);ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.set_xlabel('Retained fraction');ax.set_title(title,loc='left',fontsize=11);ax.grid(axis='x',alpha=.2);ax.spines[['top','right']].set_visible(False)
axs[0].set_yticks(range(17),labels,fontsize=11);axs[0].invert_yaxis();axs[0].tick_params(axis='y',length=2,pad=3)
fig.legend(handles=[handle(x) for x in NAT_IDS],loc='lower center',ncol=3,fontsize=11,frameon=False,handlelength=1,columnspacing=.8)
fig.subplots_adjust(left=.49,right=.96,top=.94,bottom=.19,wspace=.22)
fig.savefig(O/'coronavirus_conservation.pdf');fig.savefig(O/'coronavirus_conservation.png',dpi=180)
(O/'figure_source.json').write_text(json.dumps({'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'order':order,'all_accessions':17,'aggregation':'none','lines':'guides only, not fitted curves'},indent=2))
