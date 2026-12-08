"""Compact manuscript assets from saved measurements only; no experiment code invoked."""
from pathlib import Path
import argparse,csv,json,hashlib,shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import PercentFormatter
ROOT=Path(__file__).resolve().parents[1]; R=ROOT/'reproducibility'
IDS=['near021_bpe']+[f'near021_minimizer_k{k}' for k in (5,7,9,11,21)]+['near021_open_syncmer','near021_closed_syncmer']
LABELS=['BPE','Min. 5','Min. 7','Min. 9','Min. 11','Min. 21','Open 21','Closed 21']
COLORS=['#222222','#D55E00','#B38400','#009E73','#56B4E9','#0072B2','#8451A1','#CC79A7']
MARKERS=['o','s','v','^','P','D','X','*']; ST={k:(l,c,m) for k,l,c,m in zip(IDS,LABELS,COLORS,MARKERS)}
NAT=[IDS[i] for i in [0,1,5,6,7]]; INPUTS={}; LAYOUT={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(rel):
 p=R/rel;INPUTS[rel]=sha(p)
 with p.open() as f:return list(csv.DictReader(f))
def write(out,name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def handles(ids=NAT):return [Line2D([],[],color=ST[k][1],marker=ST[k][2],lw=.8,ms=3,label=ST[k][0]) for k in ids]
def clean(ax):
 ax.spines[['top','right']].set_visible(False);ax.tick_params(length=2,pad=2);ax.grid(axis='y',alpha=.18)
def save(out,fig,name):
 fig.canvas.draw(); ren=fig.canvas.get_renderer();w,h=fig.canvas.get_width_height()
 bad=[];fonts=[]
 for t in fig.findobj(match=matplotlib.text.Text):
  if t.get_visible() and t.get_text().strip():
   b=t.get_window_extent(ren);fonts.append(t.get_fontsize())
   if b.x0 < -1 or b.y0 < -1 or b.x1>w+1 or b.y1>h+1:bad.append(t.get_text())
 LAYOUT[name]={'size_inches':list(fig.get_size_inches()),'minimum_text_pt':min(fonts),'outside_canvas':bad}
 assert not bad,(name,bad)
 fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
 fig.savefig(out/(name+'.png'),dpi=200);plt.close(fig)
def natural(out):
 rows=read('supporting/natural_genomes/all_accessions_retention.csv')
 rr=[r for r in rows if r['configuration'] in NAT]
 # All 17 accessions contribute; variant groups are equal-accession descriptive means.
 groups={}
 for r in rr:groups.setdefault(r['genome'].replace(' (bat)',''),set()).add(r['accession'])
 order=sorted(groups,key=lambda g:np.mean([float(r['divergence_pct']) for r in rr if r['genome'].replace(' (bat)','')==g and r['configuration']==NAT[0]]))
 src=[];labels=[]
 for g in order:
  acc=sorted(groups[g]);ds=[float(next(r['divergence_pct'] for r in rr if r['accession']==a)) for a in acc]
  name=g.replace('Pangolin CoV','Pangolin').replace('BANAL-20-52','BANAL-20-52')
  dslabel=f'{min(ds):.3f}–{max(ds):.3f}%' if len(acc)>1 else f'{ds[0]:.2f}%'
  labels.append(name+(f' ({len(acc)})' if len(acc)>1 else '')+'\n'+dslabel)
  for k in NAT:
   vals=[float(r['selected_pct']) for r in rr if r['accession'] in acc and r['configuration']==k]
   src.append(dict(group=g,config_id=k,accessions=';'.join(acc),n=len(vals),mean_pct=float(np.mean(vals)),min_pct=min(vals),max_pct=max(vals),divergence_min_pct=min(ds),divergence_max_pct=max(ds)))
 write(out,'natural_display.csv',src)
 fig,ax=plt.subplots(figsize=(6.5,2.25));fig.subplots_adjust(left=.08,right=.99,top=.82,bottom=.43)
 for k in NAT:
  s=[next(r for r in src if r['group']==g and r['config_id']==k) for g in order];y=np.array([r['mean_pct'] for r in s]);lo=[r['min_pct'] for r in s];hi=[r['max_pct'] for r in s]
  ax.errorbar(range(len(order)),y,yerr=[y-lo,hi-y],color=ST[k][1],marker=ST[k][2],ms=3,lw=.8,capsize=2)
 ax.axvline(3.5,ls=':',color='gray',lw=.7);ax.set_ylim(-2,103);ax.set_yticks([0,50,100]);ax.set_ylabel('Selected (%)',labelpad=2)
 ax.set_xticks(range(len(order)),labels,fontsize=8,rotation=30,ha='right',rotation_mode='anchor');ax.tick_params(axis='x',pad=5);ax.set_xlim(-.8,len(order)-.35);clean(ax)
 fig.legend(handles=handles(),loc='upper center',bbox_to_anchor=(.53,1),ncol=5,frameon=False,columnspacing=1,handlelength=1.1,handletextpad=.35)
 save(out,fig,'coronavirus_conservation')
def sweep(out):
 met=read('supporting/parameter_sweep/results/reference_metrics.csv');ret=read('supporting/parameter_sweep/results/retention.csv');lookup={r['config_id']:r for r in met}
 family={'bpe':IDS[0],'minimizer_k5':IDS[1],'minimizer_k21':IDS[5],'open_syncmer':IDS[6],'closed_syncmer':IDS[7]}
 source=[];fig,axs=plt.subplots(1,3,figsize=(6.5,1.85));fig.subplots_adjust(left=.07,right=.99,top=.73,bottom=.25,wspace=.32)
 for ax,acc,title in zip(axs[:2],['PZ765866.1','MN996532.2'],['A  Omicron','B  RaTG13']):
  for fam,k in family.items():
   rows=sorted([r for r in ret if r['accession']==acc and r['family']==fam and r['view']=='aligned_support'],key=lambda r:float(lookup[r['config_id']]['density']))
   x=[float(lookup[r['config_id']]['density']) for r in rows];y=[100*float(r['selected_retention']) for r in rows]
   ax.plot(x,y,color=ST[k][1],marker=ST[k][2],ms=2.7,lw=.75)
   source.extend(dict(panel=title,config_id=r['config_id'],x=xx,y=yy) for r,xx,yy in zip(rows,x,y))
  ax.set_title(title,loc='left',fontsize=9,pad=3);ax.set_ylim(94,100.4) if acc=='PZ765866.1' else ax.set_ylim(-2,102)
  if acc=='PZ765866.1':ax.set_yticks([94,97,100]);ax.text(.98,.06,'expanded scale',ha='right',transform=ax.transAxes,fontsize=8)
  else:ax.set_yticks([0,50,100])
  ax.set_ylabel('Selected (%)',labelpad=1)
 for fam,k in family.items():
  rows=sorted([r for r in met if r['family']==fam],key=lambda r:float(r['density']))
  x=[float(r['density']) for r in rows];y=[100*float(r['full_reference_uniqueness']) for r in rows]
  axs[2].plot(x,y,color=ST[k][1],marker=ST[k][2],ms=2.7,lw=.75)
  source.extend(dict(panel='C  Uniqueness',config_id=r['config_id'],x=xx,y=yy) for r,xx,yy in zip(rows,x,y))
 axs[2].set_title('C  Unique in reference',loc='left',fontsize=9,pad=3);axs[2].set_ylim(-2,102);axs[2].set_yticks([0,50,100]);axs[2].set_ylabel('Unique (%)',labelpad=1)
 for ax in axs:ax.set_xlabel('Reference density',labelpad=2);ax.set_xticks([0,.3,.6]);clean(ax)
 fig.legend(handles=handles(),loc='upper center',bbox_to_anchor=(.53,1.02),ncol=5,frameon=False,columnspacing=1,handlelength=1.1,handletextpad=.35)
 write(out,'sweep_display.csv',source);save(out,fig,'density_sweep')
def spatial(out):
 base='supporting/multiscale_spatial/derived/'
 bins=read(base+'whole_genome_bins.csv');events=read(base+'mutation_tracks.csv');genes=read(base+'reference_genes.csv');seeds=read(base+'individual_spike_status.csv')
 order=[IDS[5],IDS[6],IDS[7],IDS[0],IDS[1]]
 fig=plt.figure(figsize=(6.5,2.65));left=.095;width=.535
 gene=fig.add_axes([left,.86,width,.09]);gene.set_xlim(0,29903);gene.set_ylim(0,1);gene.axis('off')
 for g in genes:
  a,b=int(g['reference_start']),int(g['reference_end']);gene.add_patch(Rectangle((a,.05),b-a,.24,color='#237eab' if g['gene']=='S' else '#9cb5c5',lw=0))
  if g['gene'] in ['ORF1ab','S','N']:gene.text((a+b)/2,.39,g['gene'],ha='center',fontsize=8)
 # All gene intervals displayed; full feature names in archive.
 gene.text(0,.9,'Reference genes',fontsize=9,va='center')
 cmap=plt.get_cmap('YlOrRd').copy();cmap.set_bad('#b0b0b0');export=[]
 for accession,y,title in [('PZ765866.1',.52,'A  Omicron'),('MN996532.2',.19,'B  RaTG13')]:
  ax=fig.add_axes([left,y,width,.21]);mutation=fig.add_axes([left,y+.215,width,.05]);mutation.set_xlim(0,29903);mutation.set_ylim(0,2);mutation.axis('off')
  arr=[]
  for k in order:
   rr=sorted([r for r in bins if r['accession']==accession and r['config_id']==k],key=lambda r:int(r['bin_start']));assert len(rr)==60
   arr.append([float(r['selected_loss']) if int(r['baseline_count']) else np.nan for r in rr]);export+=rr
  mesh=ax.pcolormesh([i*500 for i in range(60)]+[29903],range(6),np.ma.masked_invalid(arr),cmap=cmap,vmin=0,vmax=1)
  for e in events:
   if e['accession']!=accession:continue
   a,b=int(e['reference_start']),int(e['reference_end']);kind=e['kind']
   if kind=='terminal_reference_unaligned':
    mutation.axvspan(a,b,color='#b0b0b0');ax.axvspan(a,b,color='#b0b0b0',zorder=3)
   elif kind=='substitution':mutation.vlines(a,0,.8,color='#222222',lw=.35)
   elif kind=='internal_insertion':mutation.vlines(a,1,1.9,color='#009E73',lw=.6)
   elif kind=='internal_deletion':mutation.add_patch(Rectangle((a,1),max(b-a,6),.9,color='#D55E00',lw=0))
  ax.add_patch(Rectangle((22500,0),500,5,fill=False,lw=.8,edgecolor='black',linestyle='--',zorder=4))
  ax.set_ylim(5,0);ax.set_xlim(0,29903);ax.set_yticks(np.arange(5)+.5,[ST[k][0] for k in order],fontsize=8);ax.tick_params(length=0,pad=2)
  ax.set_xticks([0,10000,20000,29903],['0','10','20','29.9']);ax.tick_params(axis='x',labelbottom=accession=='MN996532.2')
  if accession=='MN996532.2':ax.set_xlabel('Reference position (kb)',labelpad=1)
  ax.text(0,1.32,title,transform=ax.transAxes,fontsize=9,weight='bold',va='bottom')
 write(out,'spatial_bins_display.csv',export)
 cax=fig.add_axes([.65,.22,.012,.48]);cb=fig.colorbar(mesh,cax=cax,ticks=[0,.5,1]);cb.ax.tick_params(labelsize=8,length=2,pad=1);cb.ax.set_title('Loss',fontsize=8,pad=3)
 ax=fig.add_axes([.79,.24,.195,.55]);lo,hi=21735,21800;ax.axvspan(21764,21770,color='#f6cfb7',zorder=0)
 sc={'selected_survives':'#666666','content_survives_not_reselected':'#0072B2','content_lost':'#D55E00'};sel=[]
 for i,k in enumerate(order):
  rr=sorted([r for r in seeds if r['config_id']==k and r['accession']=='PZ765866.1' and int(r['reference_start'])<hi and int(r['reference_end'])>lo and r['aligned_support']=='1'],key=lambda r:int(r['reference_start']));ends=[]
  for r in rr:
   a,b=int(r['reference_start']),int(r['reference_end']);lane=next((j for j,v in enumerate(ends) if v<=a),len(ends))
   if lane==len(ends):ends.append(b)
   else:ends[lane]=b
   yy=i+.15+lane*.10;assert yy<i+.95
   ax.hlines(yy,max(a,lo),min(b,hi),color=sc[r['status']],lw=1.15);sel.append(r)
 ax.set_ylim(5,0);ax.set_xlim(lo,hi);ax.set_yticks(np.arange(5)+.4,[ST[k][0] for k in order],fontsize=8);ax.set_xticks([21740,21790],['21,740','21,790']);ax.tick_params(length=2,pad=2);ax.set_xlabel('Reference base',labelpad=2);ax.set_title('C  Deletion detail',fontsize=9,pad=6);ax.spines[['top','right']].set_visible(False)
 write(out,'spatial_seed_display.csv',sel)
 fig.text(.10,.018,'Seed intervals: ',fontsize=8)
 fig.legend(handles=[Line2D([],[],color=c,lw=2,label=l) for c,l in [('#666666','selected'),('#0072B2','content only'),('#D55E00','content lost')]],loc='lower center',bbox_to_anchor=(.64,-.01),ncol=3,frameon=False,fontsize=8,handlelength=1,columnspacing=.8)
 save(out,fig,'spatial_conservation')
def recovery(out):
 rows=read('outputs/final/figures_revision1/source_figure02_recovery_150.csv');write(out,'recovery_display.csv',rows)
 fig,axs=plt.subplots(1,2,figsize=(6.5,2.05));fig.subplots_adjust(left=.08,right=.99,bottom=.24,top=.70,wspace=.30)
 for k in IDS:
  rr=sorted([r for r in rows if r['config_id']==k],key=lambda r:float(r['p']));y=np.array([float(r['unique_correct_fraction']) for r in rr]);lo=np.array([float(r['unique_correct_ci_lower']) for r in rr]);hi=np.array([float(r['unique_correct_ci_upper']) for r in rr])
  axs[0].errorbar([100*float(r['p']) for r in rr],100*y,yerr=100*np.maximum(0,[y-lo,hi-y]),color=ST[k][1],marker=ST[k][2],ms=3,lw=.75,capsize=1)
  r=next(r for r in rr if float(r['p'])==.2);x=float(r['feasible_candidate_offsets_mean']);y=float(r['unique_correct_fraction'])*100
  axs[1].errorbar(x,y,xerr=[[x-float(r['feasible_candidate_offsets_mean_ci_lower'])],[float(r['feasible_candidate_offsets_mean_ci_upper'])-x]],yerr=[[y-100*float(r['unique_correct_ci_lower'])],[100*float(r['unique_correct_ci_upper'])-y]],color=ST[k][1],marker=ST[k][2],ms=4,lw=.6,capsize=1)
 for ax in axs:ax.set_ylim(-3,104);ax.set_yticks([0,50,100]);ax.set_ylabel('Recovery (%)',labelpad=2);clean(ax)
 axs[0].set_xlim(-.5,20.5);axs[0].set_xticks([0,5,10,15,20]);axs[0].set_xlabel('Substitutions (%)',labelpad=2);axs[0].set_title('A  150-base fragments',loc='left',fontsize=9,pad=3)
 axs[1].set_xscale('log');axs[1].set_xlim(.07,1700);axs[1].set_xticks([.1,1,10,100,1000],['0.1','1','10','100','1,000']);axs[1].set_xlabel('Mean feasible offsets (log scale)',labelpad=2);axs[1].set_title('B  At 20% substitutions',loc='left',fontsize=9,pad=3)
 fig.legend(handles=handles(IDS),loc='upper center',bbox_to_anchor=(.53,1.03),ncol=4,frameon=False,columnspacing=1.5,handlelength=1.1,handletextpad=.4)
 save(out,fig,'fragment_recovery')
def robustness(out):
 rows=read('supporting/natural_genomes/robustness_relatives.csv');src=[]
 genomes=sorted({r['genome'] for r in rows},key=lambda g:float(next(r['divergence_pct'] for r in rows if r['genome']==g)))
 text=['% Saved results only; retention fractions; 11-point table text.',r'\begingroup',r'\setlength{\tabcolsep}{3pt}',r'\begin{tabular}{lr rrr rrr}',r'\toprule',r' & & \multicolumn{3}{c}{Target 0.21} & \multicolumn{3}{c}{Target 0.18} \\',r'\cmidrule(lr){3-5}\cmidrule(lr){6-8}',r'Genome & Div. (\%) & Min. & Open & Closed & Min. & Open & Closed \\',r'\midrule']
 for g in genomes:
  vals=[]
  for target,budget in [('0.21','near021'),('0.18','fixed21_near018')]:
   for method in ['minimizer_k21','open_syncmer','closed_syncmer']:
    rr=[r for r in rows if r['genome']==g and float(r['target'])==float(target) and r['configuration'].endswith(method)]
    assert len(rr)==1;rr=rr[0];assert rr['matched']=='True';src.append(rr);vals.append(f"{int(rr['selected'])/int(rr['baseline']):.3f}")
  div=float(src[-1]['divergence_pct']);text.append(g.replace(' (bat)','')+f' & {div:.2f} & '+' & '.join(vals)+r' \\')
 text += [r'\bottomrule',r'\end{tabular}',r'\endgroup'];(out/'coronavirus_robustness.tex').write_text('\n'.join(text)+'\n');write(out,'robustness_display.csv',src)
def main():
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=R/'supporting/compact_manuscript');p.add_argument('--publish',action='store_true');a=p.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=True)
 plt.rcParams.update({'font.size':8.5,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'ps.fonttype':42})
 natural(out);sweep(out);spatial(out);recovery(out);robustness(out)
 (out/'receipt.json').write_text(json.dumps({'scope':'Presentation of frozen results only','input_hashes':INPUTS,'layout':LAYOUT,'source_sha256':sha(Path(__file__)),'natural_aggregation':'Equal-accession mean and min/max range for each of four variant groups; all six relatives individually; all17 accessions included','outputs':{p.name:sha(p) for p in out.iterdir() if p.is_file() and p.name!='receipt.json'}},indent=2)+'\n')
 if a.publish:
  for name in ['coronavirus_conservation','density_sweep','spatial_conservation','fragment_recovery']:shutil.copy2(out/(name+'.pdf'),ROOT/'figures'/(name+'.pdf'))
  shutil.copy2(out/'coronavirus_robustness.tex',ROOT/'tables/coronavirus_robustness.tex')
 print(out)
if __name__=='__main__':main()
