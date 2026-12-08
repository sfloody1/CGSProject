"""Receipt-bound publication assets from the completed final group study.

AI-assisted presentation code only. Does not select seeds, fit BPE, score queries,
rerun alignments or modify the frozen experimental/statistical implementation.
Run: MPLCONFIGDIR=/tmp/cgs-final-mpl python3 -m final_study.figures
"""
from pathlib import Path
from collections import defaultdict
import argparse, csv, hashlib, json, math, shutil, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, ScalarFormatter

ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'outputs/final'
IDS=['near021_bpe']+[f'near021_minimizer_k{k}' for k in (5,7,9,11,21)]+['near021_open_syncmer','near021_closed_syncmer']
SHORT=['BPE','Min. 5','Min. 7','Min. 9','Min. 11','Min. 21','Open 21','Closed 21']
NAMES=['BPE','Minimizer k=5','Minimizer k=7','Minimizer k=9','Minimizer k=11','Minimizer k=21','Open syncmer k=21','Closed syncmer k=21']
COLORS=['#222222','#D55E00','#B38400','#009E73','#56B4E9','#0072B2','#8451A1','#CC79A7']
MARKERS=['o','s','v','^','P','D','X','*']
STYLE={k:dict(label=label,name=name,color=c,marker=m) for k,label,name,c,m in zip(IDS,SHORT,NAMES,COLORS,MARKERS)}
NAT_IDS=[IDS[i] for i in (0,1,5,6,7)]
RATES=[0,.005,.04,.10,.20]

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):return json.loads(Path(path).read_text())
def rows(path):
    with Path(path).open(newline='') as f:return list(csv.DictReader(f))
def number(row,key):return float(row[key]) if row[key] not in ('',None) else math.nan
def write_rows(path,data):
    keys=list(dict.fromkeys(k for r in data for k in r))
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(data)
def dump(path,data):Path(path).write_text(json.dumps(data,indent=2,sort_keys=True)+'\n')
def verify(receipt,path,field):
    expected=receipt[field]
    if isinstance(expected,dict):expected=expected[Path(path).name]
    if digest(path)!=expected:raise ValueError('Upstream output changed: '+str(path))
def clean(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color='#dedede',lw=.45,zorder=0)
    ax.tick_params(length=2.5,width=.6,pad=2)
def fraction_axis(ax,label):
    ax.set_ylim(-.025,1.035);ax.set_yticks([0,.5,1]);ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.set_ylabel(label,labelpad=2);clean(ax)
def handle(key):
    s=STYLE[key]
    return Line2D([],[],color=s['color'],marker=s['marker'],lw=1,ms=4,label=s['label'])
MAIN_LAYOUT_CHECKS={}
def save(fig,out,name):
    if name in {'figure01_natural_retention','figure02_recovery_workload','figure03_paired_map'}:
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer();width,height=fig.canvas.get_width_height()
        texts=[t for t in fig.findobj(match=matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
        outside=[]
        for t in texts:
            b=t.get_window_extent(renderer)
            if b.x0 < -1 or b.y0 < -1 or b.x1 > width+1 or b.y1 > height+1:
                outside.append(dict(text=t.get_text(),bounds=list(b.bounds)))
        MAIN_LAYOUT_CHECKS[name]=dict(text_count=len(texts),font_sizes_pt=sorted(set(t.get_fontsize() for t in texts)),outside_canvas=outside)
        dump(out/'main_layout_checks.json',MAIN_LAYOUT_CHECKS)
        if outside or any(t.get_fontsize()<11 for t in texts):
            raise ValueError('Main figure lettering/layout failed: '+name+' '+str(outside))
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'final_study.figures'})
    fig.savefig(out/(name+'.png'),dpi=260)
    plt.close(fig)
def source_rows(data,**extra):return [dict(**r,**extra) for r in data]

def natural_figure(data,coverage,out):
    cov={r['accession']:r for r in coverage}
    primary=[dict(r,divergence=float(cov[r['accession']]['divergence']),display_label=STYLE[r['config_id']]['label']) for r in data if r['view']=='aligned_support' and r['config_id'] in IDS]
    assert len(primary)==17*8 and len({r['accession'] for r in primary})==17
    write_rows(out/'source_figure01_natural_all_methods.csv',primary)
    fig,axs=plt.subplots(1,2,figsize=(6.5,2.65))
    for ax,metric,title in zip(axs,['content_retention','selected_retention'],['A  Exact content','B  Content + selection']):
        for key in NAT_IDS:
            s=STYLE[key]; rr=sorted((r for r in primary if r['config_id']==key),key=lambda r:r['divergence'])
            ax.plot([r['divergence']*100 for r in rr],[number(r,metric) for r in rr],color=s['color'],marker=s['marker'],lw=.85,ms=3.1,alpha=.95)
        ax.set_xscale('log');ax.set_xlim(.12,25);ax.set_xticks([.2,1,4,10,20]);ax.set_xticklabels(['0.2','1','4','10','20'])
        ax.set_xlabel('Divergence (%)',labelpad=2)
        ax.set_title(title,loc='left',fontsize=11,fontweight='bold',pad=3)
        fraction_axis(ax,'Retained fraction' if ax is axs[0] else '')
    fig.legend(handles=[handle(k) for k in NAT_IDS],loc='lower center',bbox_to_anchor=(.53,-.015),ncol=5,frameon=False,columnspacing=1.1,handlelength=1.6,handletextpad=.35,fontsize=11)
    fig.subplots_adjust(left=.13,right=.98,bottom=.32,top=.88,wspace=.40)
    save(fig,out,'figure01_natural_retention')
    return primary

def recovery_panel(ax,aggregate,length,show_xlabel=True):
    for key in IDS:
        s=STYLE[key]; rr=sorted((r for r in aggregate if r['config_id']==key and int(r['query_length'])==length),key=lambda r:number(r,'p'))
        assert len(rr)==5
        y=np.array([number(r,'unique_correct_fraction') for r in rr]);lo=np.array([number(r,'unique_correct_ci_lower') for r in rr]);hi=np.array([number(r,'unique_correct_ci_upper') for r in rr])
        ax.errorbar(np.array([number(r,'p') for r in rr])*100,y,yerr=np.maximum(0,np.vstack([y-lo,hi-y])),color=s['color'],marker=s['marker'],lw=.9,ms=3.3,capsize=1.4,elinewidth=.6)
    ax.set_xticks([0,5,10,15,20]);ax.set_xlim(-.6,20.6)
    if show_xlabel:ax.set_xlabel('Substitution probability (%)',labelpad=2)
    fraction_axis(ax,'Unique correct recovery')

def recovery_figure(aggregate,paired,out):
    main=[r for r in aggregate if int(r['query_length'])==150 and r['config_id'] in IDS]
    write_rows(out/'source_figure02_recovery_150.csv',main)
    write_rows(out/'source_figure02_paired_150.csv',[r for r in paired if int(r['query_length'])==150])
    fig,axs=plt.subplots(1,2,figsize=(6.5,3.15))
    recovery_panel(axs[0],main,150)
    axs[0].set_ylabel('Unique recovery')
    axs[0].set_title('A  Recovery (150 bases)',loc='left',fontweight='bold',fontsize=11,pad=3)
    offsets={'near021_bpe':(-33,-35),'near021_minimizer_k5':(-35,-15),'near021_minimizer_k7':(-10,7),'near021_minimizer_k9':(4,7),'near021_minimizer_k11':(-11,-16)}
    for key in IDS:
        r=next(r for r in main if r['config_id']==key and number(r,'p')==.2);s=STYLE[key]
        x=number(r,'feasible_candidate_offsets_mean');y=number(r,'unique_correct_fraction')
        xe=np.maximum(0,[[x-number(r,'feasible_candidate_offsets_mean_ci_lower')],[number(r,'feasible_candidate_offsets_mean_ci_upper')-x]])
        ye=np.maximum(0,[[y-number(r,'unique_correct_ci_lower')],[number(r,'unique_correct_ci_upper')-y]])
        axs[1].errorbar(x,y,xerr=xe,yerr=ye,fmt=s['marker'],color=s['color'],ms=4,capsize=1.3,lw=.6)
        label=s['label'].replace('Min. ','M').replace('Open 21','Open').replace('Closed 21','Closed')
        if key in offsets:
            axs[1].annotate(label,(x,y),xytext=offsets[key],textcoords='offset points',fontsize=11,color=s['color'],arrowprops=dict(arrowstyle='-',lw=.4,color=s['color']),annotation_clip=False)
    axs[1].annotate('21-base seeds',(.137,.137),xytext=(.22,.35),fontsize=11,color='#555555',arrowprops=dict(arrowstyle='-',lw=.5,color='#555555'))
    axs[1].set_xscale('log');axs[1].set_xlim(.07,1900);axs[1].set_xticks([.1,1,10,100,1000]);axs[1].set_xticklabels(['0.1','1','10','100','1,000'])
    axs[1].set_xlabel('Mean feasible offsets (log)',labelpad=2)
    fraction_axis(axs[1],'Recovery');axs[1].set_title('B  Workload at 20%',loc='left',fontweight='bold',fontsize=11,pad=3)
    fig.legend(handles=[handle(k) for k in IDS],loc='lower center',bbox_to_anchor=(.52,-.015),ncol=4,frameon=False,columnspacing=1.0,handlelength=1.4,handletextpad=.35,fontsize=11)
    fig.subplots_adjust(left=.13,right=.985,bottom=.34,top=.89,wspace=.45)
    save(fig,out,'figure02_recovery_workload')

def length_mechanism(length_rows,out):
    write_rows(out/'source_figureS1_length_counts.csv',length_rows)
    pooled=[]
    for key in IDS:
        for p in RATES:
            rr=[r for r in length_rows if r['config_id']==key and int(r['query_length'])==150 and number(r,'p')==p]
            n=sum(int(r['baseline_count']) for r in rr);c=sum(int(r['content_surviving']) for r in rr);z=sum(int(r['selected_surviving']) for r in rr);e=sum(number(r,'expected_count') for r in rr)
            assert n and 0<=z<=c<=n
            pooled.append(dict(config_id=key,p=p,query_length=150,baseline_count=n,content_surviving=c,selected_surviving=z,expected_count=e,content_retention=c/n,selected_retention=z/n,expected_content=e/n,conditional_reselection=z/c if c else math.nan))
    write_rows(out/'source_figureS1_pooled.csv',pooled)
    fig,axs=plt.subplots(2,2,figsize=(6.5,4.7))
    for key in IDS:
        s=STYLE[key];rr=[r for r in pooled if r['config_id']==key];x=[r['p']*100 for r in rr]
        axs[0,0].plot(x,[r['content_retention'] for r in rr],color=s['color'],marker=s['marker'],lw=1,ms=3)
        axs[0,0].plot(x,[r['expected_content'] for r in rr],color=s['color'],ls='--',lw=.7,alpha=.65)
        axs[0,1].plot(x,[r['conditional_reselection'] for r in rr],color=s['color'],marker=s['marker'],lw=1,ms=3)
    for ax,title,ylabel in [(axs[0,0],'A  Measured and expected content','Exact-content retention'),(axs[0,1],'B  Conditional reselection','Conditional reselection')]:
        fraction_axis(ax,ylabel);ax.set_title(title,loc='left',fontsize=9,fontweight='bold');ax.set_xlabel('Substitution probability (%)');ax.set_xticks([0,5,10,15,20])
    rr=sorted((r for r in length_rows if r['config_id']=='near021_bpe' and int(r['query_length'])==150 and number(r,'p')==.2),key=lambda r:int(r['seed_length']))
    lengths=np.array([int(r['seed_length']) for r in rr]);n=np.array([int(r['baseline_count']) for r in rr]);c=np.array([int(r['content_surviving']) for r in rr]);z=np.array([int(r['selected_surviving']) for r in rr])
    axs[1,0].plot(lengths,c/n,'o-',color='#222222',ms=3,lw=1,label='Content')
    axs[1,0].plot(lengths,.8**lengths,'--',color='#777777',lw=1,label='Expected content')
    axs[1,0].plot(lengths,z/n,'s-',color='#D55E00',ms=3,lw=1,label='Selected')
    fraction_axis(axs[1,0],'Retained fraction');axs[1,0].set_title('C  BPE retention by length (20%)',loc='left',fontsize=9,fontweight='bold');axs[1,0].set_xlabel('Baseline token length (bases)');axs[1,0].legend(frameon=False,fontsize=7.5)
    axs[1,1].bar(lengths,n,color='#777777',width=.8);axs[1,1].set_yscale('log');axs[1,1].set_ylabel('Baseline occurrences (log)');axs[1,1].set_xlabel('Baseline token length (bases)');axs[1,1].set_title('D  Baseline length support',loc='left',fontsize=9,fontweight='bold');clean(axs[1,1])
    fig.legend(handles=[handle(k) for k in IDS],loc='lower center',bbox_to_anchor=(.52,-.005),ncol=4,frameon=False,fontsize=8)
    fig.subplots_adjust(left=.09,right=.985,bottom=.16,top=.94,wspace=.35,hspace=.6)
    save(fig,out,'figureS1_length_mechanism')
    return pooled

def query_length_figure(aggregate,out):
    selected=[r for r in aggregate if int(r['query_length']) in (50,250)]
    write_rows(out/'source_figureS2_query_length.csv',selected)
    fig,axs=plt.subplots(1,2,figsize=(6.5,2.65))
    for ax,length in zip(axs,[50,250]):
        recovery_panel(ax,selected,length);ax.set_title(f'{"A" if length==50 else "B"}  {length}-base fragments',loc='left',fontweight='bold',fontsize=9)
    fig.legend(handles=[handle(k) for k in IDS],loc='lower center',bbox_to_anchor=(.52,-.01),ncol=4,frameon=False,fontsize=8)
    fig.subplots_adjust(left=.085,right=.985,bottom=.29,top=.90,wspace=.28)
    save(fig,out,'figureS2_query_length')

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
        ax.set_title(title,loc='left',fontsize=11,fontweight='bold',pad=4)
        ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0,pad=4)
    fig.subplots_adjust(left=.15,right=.82,top=.85,bottom=.30,wspace=.15)
    cax=fig.add_axes([.845,.30,.018,.55]);cb=fig.colorbar(mesh,cax=cax,ticks=[0,.5,1]);cb.ax.set_yticklabels(['0%','50%','100%']);cb.ax.tick_params(labelsize=11,length=2,pad=2)
    cb.set_label('Selected-seed loss',fontsize=11,labelpad=4)
    legends=[Line2D([],[],color='#383838',lw=1,label='Substitutions (upper track)'),Line2D([],[],color='#238695',lw=1.2,label='Internal indels (lower track)')]
    fig.legend(handles=legends,loc='lower center',bbox_to_anchor=(.48,.005),ncol=2,frameon=False,fontsize=11,handlelength=1.4,columnspacing=1.2)
    save(fig,out,'figure03_paired_map')

def table(representation,configs,out):
    full={r['config_id']:r for r in representation if r['region']=='full_index'}
    cfg={r['id']:r for r in configs}
    data=[];tex=[]
    for key in IDS:
        r=full[key];c=cfg[key]
        if c['method']=='minimizer':params=f"w={c['w']}"
        elif c['method']=='syncmer':params=f"s={c['s']}, t={c['t']}"
        elif c['method']=='closed_syncmer':params=f"s={c['s']}"
        else:params=f"{c['merges']} rules"
        data.append(dict(r,display_name=STYLE[key]['name'],parameters=params,index_kib=int(r['index_bytes'])/1024,model_kib=int(r['model_bytes'])/1024))
        name=STYLE[key]['label'].replace('Min. ','Minimizer ').replace('Open 21','Open syncmer').replace('Closed 21','Closed syncmer')
        tex.append(f"{name} & {params} & {number(r,'density'):.3f} & {number(r,'mean_length'):.2f} & {number(r,'gap_cv'):.2f} & {int(r['max_gap'])} & {int(r['index_bytes'])/1024:.1f} "+r'\\')
    write_rows(out/'table01_configurations.csv',data)
    text='\n'.join([r'% Generated from verified final representation outputs; retain 11-point normal size.',r'\begingroup',r'\normalsize',r'\setlength{\tabcolsep}{2.5pt}',r'\begin{tabular}{llrrrrr}',r'\toprule',r'Method & Parameter & $\rho$ & $\bar\ell$ & Gap CV & Max. gap & KiB \\',r'\midrule',*tex,r'\bottomrule',r'\end{tabular}',r'\endgroup',''])
    (out/'table01_configurations.tex').write_text(text)
    md=['| Method | Parameters | Density | Mean length | Gap CV | Max gap | Index KiB | Model KiB | Full-ref unique % | Index unique % |','|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in data:md.append(f"| {r['display_name']} | {r['parameters']} | {number(r,'density'):.6f} | {number(r,'mean_length'):.3f} | {number(r,'gap_cv'):.3f} | {r['max_gap']} | {r['index_kib']:.2f} | {r['model_kib']:.2f} | {100*number(r,'full_reference_unique_fraction'):.4f} | {100*number(r,'selected_index_unique_fraction'):.4f} |")
    (out/'tableS1_full_representation.md').write_text('\n'.join(md)+'\n')
    write_rows(out/'tableS1_full_representation.csv',data)
    return data

def summary(table_data,aggregate,paired,pooled,natural,out,path):
    lines=['# Verified final result summary','', 'All numbers below come from final forward-policy outputs. BPE trains on the complete indexed reference (1024 requested merges; 950 learned). The natural primary denominator is whole selected reference intervals inside aligned terminal support. Simulated source recovery uses all 1000 families per condition, includes failed/tied/no-hit outcomes, and is a constant-offset substitution-only diagnostic, not complete alignment accuracy.','',
    f"Reference densities range {min(number(r,'density') for r in table_data):.6f}–{max(number(r,'density') for r in table_data):.6f}; max/min={max(number(r,'density') for r in table_data)/min(number(r,'density') for r in table_data):.6f}. BPE mean length is {number(table_data[0],'mean_length'):.6f}. BPE f_R uniqueness is zero; its f_I-unique fraction is {100*number(table_data[0],'selected_index_unique_fraction'):.4f}%. Full-reference versus selected-index frequency remains explicit in Table S1.",'','## Main 150-base outcome at 20% substitutions','',
    '| Method | Unique correct /1000 | Wilson 95% interval (%) | Mean feasible offsets | Mean exact hit pairs |','|---|---:|---:|---:|---:|']
    for key in IDS:
        r=next(r for r in aggregate if r['config_id']==key and int(r['query_length'])==150 and number(r,'p')==.2)
        lines.append(f"| {STYLE[key]['name']} | {r['unique_correct_numerator']} | {100*number(r,'unique_correct_ci_lower'):.2f}–{100*number(r,'unique_correct_ci_upper'):.2f} | {number(r,'feasible_candidate_offsets_mean'):.3f} | {number(r,'hit_pairs_mean'):.3f} |")
    pair=next(r for r in paired if r['second_config_id']=='near021_minimizer_k5' and int(r['query_length'])==150 and number(r,'p')==.2)
    lines+=['',f"BPE minus k=5 recovery difference: {100*number(pair,'unique_correct_difference'):.2f} percentage points; conservative paired 95% interval [{100*number(pair,'unique_correct_ci_lower'):.2f}, {100*number(pair,'unique_correct_ci_upper'):.2f}]. Discordances: BPE only {pair['unique_correct_first_only']}, k=5 only {pair['unique_correct_second_only']}. This interval does not establish a difference or equivalence. BPE/k=5 candidate-mean ratio: {number(pair,'feasible_candidate_offsets_ratio'):.3f}, paired family-bootstrap 95% interval [{number(pair,'feasible_candidate_offsets_ratio_ci_lower'):.3f}, {number(pair,'feasible_candidate_offsets_ratio_ci_upper'):.3f}]. Workload counts are not runtime or memory.",'']
    for key in ['near021_bpe','near021_minimizer_k11']:
        r=next(r for r in aggregate if r['config_id']==key and int(r['query_length'])==150 and number(r,'p')==.1)
        lines.append(f"At 10% substitutions, {STYLE[key]['name']} recovers {r['unique_correct_numerator']}/1000 (Wilson [{100*number(r,'unique_correct_ci_lower'):.2f}%, {100*number(r,'unique_correct_ci_upper'):.2f}%]) with {number(r,'feasible_candidate_offsets_mean'):.3f} mean feasible offsets.")
    lines+=['','## Retention and natural-genome support','', '| Method | Baseline seeds (150 bases, p=.20) | Content retained | Expected content | Selected retained | Conditional reselection |','|---|---:|---:|---:|---:|---:|']
    for key in IDS:
        r=next(r for r in pooled if r['config_id']==key and r['p']==.2)
        lines.append(f"| {STYLE[key]['name']} | {r['baseline_count']} | {r['content_retention']:.4f} | {r['expected_content']:.4f} | {r['selected_retention']:.4f} | {r['conditional_reselection']:.4f} |")
    lines+=['','These are pooled occurrence fractions, not independent-seed confidence intervals. Expected content uses the complete baseline length histogram, not the mean length. Source CSV retains every count and length.','', '| Natural genome | BPE selected | Min.5 selected | Min.21 selected | Open21 selected | Closed21 selected |','|---|---:|---:|---:|---:|---:|']
    for accession in ['MZ937000.1','MN996532.2','MZ081381.1','MT121216.1','MG772933.1','NC_004718.3']:
        rr=[next(r for r in natural if r['accession']==accession and r['config_id']==key) for key in NAT_IDS]
        lines.append('| '+rr[0]['label']+' | '+' | '.join(f"{number(r,'selected_retention'):.4f}" for r in rr)+' |')
    lines+=['','All 17 non-reference accessions appear in the natural source table; the main figure shows five representative methods to remain readable. Real comparisons are descriptive, use inferred alignments, and do not constitute independent evolutionary replicates. The compact spatial map shows selected loss from the verified final map bins; the full content/selection spatial map is preserved byte-for-byte as Figure S3.','', 'Main assets: `figure01_natural_retention.pdf`, `figure02_recovery_workload.pdf`, `figure03_paired_map.pdf`, and `table01_configurations.tex` (11-point normal size). Supplementary assets: `figureS1_length_mechanism.pdf`, `figureS2_query_length.pdf`, `figureS3_full_paired_map.pdf`, full representation table and exact source CSVs. Captions and input/output identities are in `outputs/final/figures/`. Statistical intervals are per-estimand and not simultaneous across the full grid; no superiority/equivalence decision is made.']
    path.write_text('\n'.join(lines)+'\n')

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--output',default=str(BASE/'figures'));ap.add_argument('--main-only',action='store_true',help='Regenerate only the three main figures and Table 1; preserve historical/supplementary assets and summary');args=ap.parse_args();out=Path(args.output);out.mkdir(parents=True,exist_ok=True)
    # Historical receipts remain bound to their original protocol below.
    # Verify current packaged input paths against the relocation manifest.
    protocol=read(ROOT/'config/reproduction_protocol.json')
    for p,h in protocol['input_hashes'].items():
        if digest(ROOT/p)!=h:raise ValueError('Frozen input changed: '+p)
    repdir=BASE/'representation/wuhan';statdir=BASE/'statistics';natdir=BASE/'natural';recdir=BASE/'recovery/wuhan'
    rep_receipt=read(repdir/'receipt.json');stats_receipt=read(statdir/'analysis_receipt.json');nat_receipt=read(natdir/'receipt.json')
    assert rep_receipt['status']=='completed' and stats_receipt['status']=='ANALYZED' and nat_receipt['status']=='completed'
    assert rep_receipt['protocol_sha256']==nat_receipt['protocol_sha256']==digest(BASE/'protocol.json')
    inputs=[ROOT/'config/reproduction_protocol.json',BASE/'protocol.json',BASE/'calibration/configs.json',BASE/'calibration/receipt.json',repdir/'receipt.json',statdir/'analysis_receipt.json',statdir/'statistical_plan.json',natdir/'receipt.json']
    for receipt,directory,names,field in [(rep_receipt,repdir,['representation.csv','seed_length_histogram.csv','frequency_histogram.csv'],'output_hashes'),(stats_receipt,statdir,['aggregate.csv','paired.csv'],'output_sha256'),(nat_receipt,natdir,['retention.csv','coverage.csv','paired_map.pdf','paired_map.png','map_bins.csv','mutation_tracks.csv'],'output_hashes')]:
        for name in names:verify(receipt,directory/name,field);inputs.append(directory/name)
    for p,h in stats_receipt['input_sha256'].items():
        if digest(ROOT/p)!=h:raise ValueError('Statistical source changed: '+p)
        inputs.append(ROOT/p)
    lengths=[]
    for key in IDS:
        path=recdir/f'lengths_{key}.csv';lengths.extend(rows(path));inputs.append(path)
        inputs.append(recdir/f'receipt_{key}.json')
    # Independent presentation-boundary check: length-bin totals must match the
    # verified per-query outputs before a derived retention curve is published.
    derived=defaultdict(lambda:np.zeros(4,dtype=float))
    actual=defaultdict(lambda:np.zeros(4,dtype=float))
    for row in lengths:
        key=(row['config_id'],int(row['query_length']),number(row,'p'))
        derived[key]+=np.array([number(row,k) for k in ['baseline_count','content_surviving','selected_surviving','expected_count']])
    for cfg in IDS:
        with (recdir/f'perquery_{cfg}.csv').open(newline='') as f:
            for row in csv.DictReader(f):
                key=(cfg,int(row['query_length']),number(row,'p'))
                actual[key]+=np.array([number(row,'baseline_count'),number(row,'content_surviving'),number(row,'selected_surviving'),number(row,'expected_content')*number(row,'baseline_count')])
    assert derived.keys()==actual.keys() and len(actual)==120
    for key in actual:
        if not np.array_equal(derived[key][:3],actual[key][:3]) or not math.isclose(derived[key][3],actual[key][3],rel_tol=1e-10,abs_tol=1e-7):
            raise ValueError('Length-bin/per-query arithmetic differs: '+str(key))
    representation=rows(repdir/'representation.csv');configs=read(BASE/'calibration/configs.json');aggregate=rows(statdir/'aggregate.csv');paired=rows(statdir/'paired.csv')
    assert len(aggregate)==120 and {r['config_id'] for r in aggregate}==set(IDS)
    assert all(int(r['eligible_families'])==1000 for r in aggregate)
    assert all(0<=number(r,'unique_correct_fraction')<=1 for r in aggregate)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.labelsize':8.2,'xtick.labelsize':7.7,'ytick.labelsize':7.7,'axes.linewidth':.65,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
    table_data=table(representation,configs,out)
    # Approved C1: use 11-point final-size lettering only for the main assets.
    with plt.rc_context({'font.size':11,'axes.labelsize':11,'xtick.labelsize':11,'ytick.labelsize':11,'legend.fontsize':11}):
        natural=natural_figure(rows(natdir/'retention.csv'),rows(natdir/'coverage.csv'),out)
        recovery_figure(aggregate,paired,out)
        spatial_figure(rows(natdir/'map_bins.csv'),rows(natdir/'mutation_tracks.csv'),out)
    summary_path=ROOT/'research/final/results_summary.md'
    if not args.main_only:
        pooled=length_mechanism(lengths,out);query_length_figure(aggregate,out)
        for suffix in ['pdf','png']:shutil.copyfile(natdir/f'paired_map.{suffix}',out/f'figureS3_full_paired_map.{suffix}')
        summary(table_data,aggregate,paired,pooled,natural,out,summary_path)
    captions={
    'table01_configurations':'Final full-reference configurations at the near-.21 budget. All methods use the forward strand. rho is selected occurrences per base; mean length and gap CV are occurrence/within-run summaries, and Max. gap is the largest gap between consecutive starts. KiB is the common compact serialized index size, not resident memory. BPE learned 950 rules from a 1024-rule request and has a separate 27.92 KiB model. Open and closed syncmers use k=21; closed selects endpoint offsets 0 and 9. Full-reference versus selected-index uniqueness is given in the source CSV and Table S1.',
    'figure01_natural_retention':'Content survival (A) and survival with selection (B) across all 17 non-reference genomes at the final near-.21 reference-density budget. Five representative methods show BPE, the k=5 length control, k=21 minimizers and both k=21 syncmer types; intermediate k controls remain in the complete source table. Every point is an accession, with whole-seed eligibility inside paired terminal support and full-span alignment correspondence. Connecting lines aid reading and do not imply ancestry or independent biological replication. X axes are logarithmic; divergence includes internal substitutions and indels and is not simulated substitution probability.',
    'figure02_recovery_workload':'Substitution-only source-offset recovery of 150-base fragments. A: unique correct maximum across five substitution probabilities, with Wilson 95% intervals over 1000 paired query families per condition. All eight final configurations are shown. B: at 20% substitutions, recovery versus unconditional mean feasible candidate offsets on a logarithmic x axis; horizontal intervals are family-bootstrap 95% intervals and vertical intervals are Wilson 95% intervals. Feasibility uses reference bounds, not truth; all families, including ties and failures, enter denominators. Intervals are per-estimand, not simultaneous. Candidate counts measure workload and do not establish complete mapping accuracy or runtime.',
    'figure03_paired_map':'Selected-seed loss in Omicron PZ765866.1 and RaTG13 MN996532.2 at the final near-.21 reference-density budget. Each cell shows the fraction of eligible baseline seeds lost in a 500-base reference bin, using full-span exact correspondence and aligned terminal support. Five rows show BPE, minimizers k=21, open and closed syncmers k=21, and minimizers k=5. Upper black tracks mark substitutions; lower teal tracks mark internal indels. Terminal reference sequence without alignment support is shaded grey; bins with no eligible seeds are light grey. Coordinates are zero-based. The full paired content/selection map appears in Figure S3.',
    'figureS1_length_mechanism':'Length and reselection for 150-base simulated fragments. A: pooled exact-content fractions (solid markers) and baseline-length-weighted independent-substitution expectation (dashes). B: selected/content-surviving occurrence ratio. C: BPE length-specific content and selected fractions at 20% substitutions, with (1-p)^length expectation. D: baseline occurrence count at each length, logarithmic y axis, exposing the support behind C. These are occurrence-weighted summaries; overlapping seeds are not independent trials and no seed-binomial confidence interval is asserted.',
    'figureS2_query_length':'Unique-correct source-offset recovery for 50-base and 250-base fragments under the same frozen configurations and paired family construction. Wilson 95% intervals use all 1000 families per cell, including failures and ties. Both panels show all eight methods; these lengths are sensitivity analyses of the main 150-base endpoint.',
    'figureS3_full_paired_map':'Full paired content-loss and selected-seed-loss map in Omicron PZ765866.1 and RaTG13 MN996532.2, copied byte-for-byte from the verified final natural-analysis output. The map shows five methods, 500-base bins, aligned-support eligibility and full-span correspondence. Black tracks mark substitutions, teal tracks internal indels, and grey distinguishes terminal reference sequence without alignment support from bins with no eligible seeds.'}
    if args.main_only:
        captions={k:v for k,v in captions.items() if k in {'table01_configurations','figure01_natural_retention','figure02_recovery_workload','figure03_paired_map'}}
    # Keep byte-size caption derived from the actual table rather than a constant.
    captions['table01_configurations']=captions['table01_configurations'].replace('27.92 KiB',f"{table_data[0]['model_kib']:.2f} KiB")
    (out/'captions.md').write_text('\n\n'.join('## '+k+'\n\n'+v for k,v in captions.items())+'\n')
    dump(out/'captions.json',captions)
    output_files=[p for p in out.iterdir() if p.is_file() and p.name!='receipt.json']
    dump(out/'receipt.json',{'status':'GENERATED','source_code_sha256':digest(__file__),'command':'python3 -m final_study.figures --output '+str(out)+(' --main-only' if args.main_only else ''),'python':sys.version,'matplotlib':matplotlib.__version__,'numpy':np.__version__,'input_sha256':{str(p.relative_to(ROOT)):digest(p) for p in inputs},'output_sha256':{p.name:digest(p) for p in sorted(output_files)},'results_summary_sha256':None if args.main_only else digest(summary_path),'verification':{'upstream_receipt_hashes':'PASS','frozen_input_hashes':'PASS','recovery_grid':'120 cells; 8 configurations; 3 lengths; 5 rates; 1000 families/cell','length_bin_vs_per_query_counts':'120 cells PASS, exact integer totals and expected-count tolerance 1e-7 absolute / 1e-10 relative','natural_source_grid':'17 accessions x 8 main configurations','main_figure_inches':{'figure01':[6.5,2.65],'figure02':[6.5,3.15],'figure03':[6.5,2.85]},'main_table_font':'normalsize; intended 11pt article','full_spatial_map_copy':'not regenerated in main-only mode; original retained' if args.main_only else 'Figure S3 byte-identical to verified final natural output','compact_spatial_map':'600 bins checked against saved counts; selected-loss arithmetic verified','main_figure_lettering_pt':11,'main_only':args.main_only,'visual_inspection':'PENDING'},'scope':'Presentation of final outputs only; no scoring/training changes or new experiments.'})
    print('Generated publication assets:',out)

if __name__=='__main__':main()
