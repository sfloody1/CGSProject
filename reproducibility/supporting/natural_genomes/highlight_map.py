"""Presentation-only derivative of final_study.figures.spatial_figure; no scoring changes."""
import sys,csv,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from final_study.figures import write_rows,save,number
plt.rcParams.update({'font.size':11})
def spatial_figure(bins,tracks,out):
    accessions=['PZ765866.1','MN996532.2']
    methods=['near021_bpe','near021_minimizer_k21','near021_open_syncmer','near021_closed_syncmer','near021_minimizer_k5']
    selected=[r for r in bins if r['accession'] in accessions and r['config_id'] in methods and r['view']=='aligned_support']
    selected_tracks=[r for r in tracks if r['accession'] in accessions]
    write_rows(out/'source_figure03_selected_loss_bins.csv',selected)
    write_rows(out/'source_figure03_mutation_tracks.csv',selected_tracks)
    fig,axs=plt.subplots(1,2,figsize=(6.5,2.85),sharey=True)
    cmap=plt.get_cmap('YlOrRd').copy();cmap.set_bad('#d1d1d1')
    for ax,accession,title in zip(axs,accessions,['A  Omicron','B  RaTG13']):
        values=[];edges=None
        for method in methods:
            rr=sorted((r for r in selected if r['accession']==accession and r['config_id']==method),key=lambda r:int(r['bin_start']))
            e=[int(r['bin_start']) for r in rr]+[int(rr[-1]['bin_end'])]
            if edges is None:edges=e
            assert edges==e and len(rr)==60
            v=[]
            for r in rr:
                n=int(r['baseline_count']);z=int(r['selected_surviving'])
                loss=1-z/n if n else math.nan
                if n:assert math.isclose(loss,number(r,'selected_loss'),abs_tol=1e-12)
                v.append(loss)
            values.append(v)
        mesh=ax.pcolormesh(np.asarray(edges)/1000,np.arange(6),np.ma.masked_invalid(values),cmap=cmap,vmin=0,vmax=1,shading='flat',rasterized=False)
        relevant=[r for r in selected_tracks if r['accession']==accession]
        substitutions=[int(r['reference_start'])/1000 for r in relevant if r['kind']=='substitution']
        indels=[int(r['reference_start'])/1000 for r in relevant if r['kind'].startswith('internal_')]
        ax.vlines(substitutions,-.75,-.44,color='#383838',lw=.4)
        ax.vlines(indels,-.36,-.06,color='#238695',lw=.8)
        for r in relevant:
            if r['kind']=='terminal_reference_unaligned':
                ax.axvspan(int(r['reference_start'])/1000,int(r['reference_end'])/1000,color='#b5b5b5',alpha=.9,lw=0,zorder=3)
        ax.set_ylim(5,-.9);ax.set_xlim(0,29.903);ax.set_yticks(np.arange(5)+.5)
        ax.set_yticklabels(['BPE','Min. 21','Open 21','Closed 21','Min. 5'])
        ax.set_xticks([0,10,20]);ax.set_xlabel('Wuhan-Hu-1 position (kb)',labelpad=2)
        ax.add_patch(plt.Rectangle((22.5,0),.5,5,fill=False,edgecolor='#0072B2',lw=1.0,zorder=6))
        ax.set_title(title,loc='left',fontsize=11,fontweight='bold',pad=4)
        ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0,pad=4)
    fig.subplots_adjust(left=.15,right=.82,top=.85,bottom=.30,wspace=.15)
    cax=fig.add_axes([.845,.30,.018,.55]);cb=fig.colorbar(mesh,cax=cax,ticks=[0,.5,1]);cb.ax.set_yticklabels(['0%','50%','100%']);cb.ax.tick_params(labelsize=11,length=2,pad=2)
    cb.set_label('Selected-seed loss',fontsize=11,labelpad=4)
    legends=[Line2D([],[],color='#383838',lw=1,label='Substitutions (upper track)'),Line2D([],[],color='#238695',lw=1.2,label='Internal indels (lower track)')]
    fig.legend(handles=legends,loc='lower center',bbox_to_anchor=(.48,.005),ncol=2,frameon=False,fontsize=11,handlelength=1.4,columnspacing=1.2)
    save(fig,out,'highlighted_spatial_map')

if __name__=='__main__':
 read=lambda n:list(csv.DictReader((ROOT/'outputs/final/natural'/n).open()))
 spatial_figure(read('map_bins.csv'),read('mutation_tracks.csv'),Path(__file__).resolve().parent)
