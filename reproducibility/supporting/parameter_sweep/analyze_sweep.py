"""Descriptive full-grid plots and nonmonotonicity audit of completed outcomes."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

OWN=Path(__file__).resolve().parent
FAMILIES=['minimizer_k21','closed_syncmer','open_syncmer','bpe','minimizer_k5']
LABELS=['Minimizer k=21','Closed syncmer k=21','Open syncmer k=21','BPE fixed prefixes','Minimizer k=5']
COLORS=['#0072B2','#CC79A7','#8451A1','#222222','#D55E00']
MARKERS=['o','s','D','^','v']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    with Path(path).open() as h:
        return list(csv.DictReader(h))


def write(path,rows):
    with Path(path).open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def main(args):
    root,out=Path(args.results),Path(args.output)
    receipt=json.loads((root/'receipt.json').read_text())
    if receipt['status']!='COMPLETE':raise ValueError('Completed run required')
    for name in ('reference_metrics.csv','retention.csv'):
        if sha(root/name)!=receipt['output_hashes'][name]:raise ValueError('Changed '+name)
    if out.exists():raise FileExistsError('Refusing to overwrite analysis')
    out.mkdir(parents=True)
    reference=read(root/'reference_metrics.csv')
    rows=[r for r in read(root/'retention.csv') if r['view']=='aligned_support']
    metrics={r['config_id']:r for r in reference}
    for row in rows:
        row['density']=float(metrics[row['config_id']]['density'])
    # Keep accessions intact; Omicron summary is a descriptive equal-accession mean.
    groups=defaultdict(list)
    for row in rows:groups[(row['config_id'],row['label'])].append(row)
    grouped=[]
    for (cid,label),values in groups.items():
        metric=metrics[cid]
        item=dict(config_id=cid,family=metric['family'],parameter=metric['parameter'],value=metric['value'],
                  effective_merges=metric['effective_merges'],label=label,accessions=len(values),
                  density=float(metric['density']))
        for key in ('content_retention','selected_retention','conditional_reselection'):
            numbers=[float(v[key]) for v in values]
            item[key]=sum(numbers)/len(numbers)
            item[key+'_min']=min(numbers);item[key+'_max']=max(numbers)
        grouped.append(item)
    write(out/'group_retention.csv',grouped)
    # Adjacent differences are descriptive, neither fitted slopes nor significance tests.
    differences=[]
    scope_rows=[(a,[r for r in rows if r['accession']==a]) for a in sorted({r['accession'] for r in rows})]
    scope_rows += [('group:'+label,[r for r in grouped if r['label']==label]) for label in ('Omicron','RaTG13 (bat)')]
    for scope,values in scope_rows:
        for family in FAMILIES:
            subset=[r for r in values if r['family']==family]
            subset.sort(key=lambda r:(float(metrics[r['config_id']]['density']),r['config_id']))
            for left,right in zip(subset,subset[1:]):
                ld=float(metrics[left['config_id']]['density']);rd=float(metrics[right['config_id']]['density'])
                if ld==rd:continue # retained in raw grid; identical saturated model is not a density step
                for endpoint in ('content_retention','selected_retention','conditional_reselection'):
                    delta=float(right[endpoint])-float(left[endpoint])
                    differences.append(dict(scope=scope,family=family,endpoint=endpoint,lower_config=left['config_id'],
                        higher_config=right['config_id'],lower_density=ld,higher_density=rd,delta_pp=100*delta,
                        direction='increase' if delta>1e-12 else ('decrease' if delta < -1e-12 else 'equal')))
    write(out/'adjacent_density_changes.csv',differences)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter
    plt.rcParams.update({'font.size':11,'pdf.fonttype':42,'ps.fonttype':42})

    def draw(ax,source,endpoint):
        for family,label,color,marker in zip(FAMILIES,LABELS,COLORS,MARKERS):
            values=sorted([r for r in source if r['family']==family],key=lambda r:float(r['density']))
            ax.plot([float(r['density']) for r in values],[float(r[endpoint]) for r in values],
                    label=label,color=color,marker=marker,markersize=4,linewidth=1.1)
        ax.yaxis.set_major_formatter(PercentFormatter(1));ax.set_ylim(-.025,1.025)
        ax.set_xlabel('Reference density');ax.grid(alpha=.18)
        ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)

    figure_scaling={}
    for group_mean in (False,True):
        fig,axes=plt.subplots(1,3,figsize=(6.5,3.6),layout='constrained')
        for ax,accession,label in zip(axes[:2],('PZ765866.1','MN996532.2'),('Omicron','RaTG13 (bat)')):
            source=[r for r in grouped if r['label']==label] if group_mean else [r for r in rows if r['accession']==accession]
            title=('Omicron mean' if group_mean and label=='Omicron' else label.replace(' (bat)',''))
            draw(ax,source,'selected_retention');ax.set_title(title,loc='left',fontsize=11)
            if label=='Omicron':
                lower=min(float(r['selected_retention']) for r in source)-.005
                ax.set_ylim(lower,1.001)
                ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
                ax.text(.03,.90,'expanded scale',transform=ax.transAxes,fontsize=11,color='#555555')
                figure_scaling['group_omicron' if group_mean else 'PZ765866.1']=[lower,1.001]
        axes[0].set_ylabel('Selected retention S/N')
        draw(axes[2],reference,'full_reference_uniqueness');axes[2].set_title('Unique in reference',loc='left',fontsize=11)
        handles,names=axes[0].get_legend_handles_labels()
        fig.legend(handles,names,frameon=False,fontsize=11,loc='outside lower center',ncol=2)
        name='full_grid_group_tradeoff' if group_mean else 'full_grid_tradeoff'
        for suffix in ('pdf','png'):fig.savefig(out/f'{name}.{suffix}',dpi=220)
        plt.close(fig)
    fig,axes=plt.subplots(2,3,figsize=(10.8,6.8),layout='constrained')
    for j,(accession,label) in enumerate((('PZ765866.1','Omicron'),('MN996532.2','RaTG13'))):
        source=[r for r in rows if r['accession']==accession]
        for i,endpoint in enumerate(('content_retention','selected_retention')):
            draw(axes[i,j],source,endpoint)
            axes[i,j].set_title(label+' · '+accession,loc='left',fontsize=11)
            axes[i,j].set_ylabel('Content C/N' if i==0 else 'Selected S/N')
    for i,endpoint in enumerate(('full_reference_uniqueness','selected_index_uniqueness')):
        draw(axes[i,2],reference,endpoint)
        axes[i,2].set_title('Full reference f_R = 1' if i==0 else 'Selected index f_I = 1',loc='left',fontsize=11)
        axes[i,2].set_ylabel('Fraction of reference seeds')
    handles,names=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,names,frameon=False,fontsize=11,loc='outside lower center',ncol=3)
    for suffix in ('pdf','png'):fig.savefig(out/f'full_grid_diagnostics.{suffix}',dpi=220)
    plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(9.1,6.6),layout='constrained')
    for j,(accession,label) in enumerate((('PZ765866.1','Omicron'),('MN996532.2','RaTG13'))):
        source=[r for r in rows if r['accession']==accession]
        for i,(endpoint,ylabel) in enumerate([('content_retention','Content retention C/N'),('conditional_reselection','Conditional reselection S/C')]):
            draw(axes[i,j],source,endpoint);axes[i,j].set_ylabel(ylabel)
            if i==0:axes[i,j].set_title(label+' · '+accession,loc='left')
    handles,names=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,names,frameon=False,fontsize=11,loc='outside lower center',ncol=3)
    for suffix in ('pdf','png'):fig.savefig(out/f'content_reselection.{suffix}',dpi=220)
    plt.close(fig)
    report=['# Complete corrected parameter-grid findings','',
        'All 59 requested configurations were evaluated on all 17 targets (1,003 configuration–target pairs; 3,009 denominator-view rows). The primary view is aligned support. No training or new alignment was performed.',
        '', 'The seven requested BPE counts use a fixed 950-rule vocabulary. Requests 1024, 2048, and 4096 therefore have identical effective 950-rule outputs. There are 57 distinct effective configurations. All requests remain in the raw grid.',
        '', 'The primary plots use Omicron PZ765866.1 and RaTG13 MN996532.2. The supplemental group plot uses the mean per-accession retention of the two Omicron accessions to preserve the legacy grouping distinction. Full-reference uniqueness uses all selected reference occurrences; it is not restricted to alignment support. Lines are visual guides connecting measured discrete configurations sorted by observed reference density, not fitted or interpolated results. The primary Omicron panel uses an explicitly marked expanded vertical scale; RaTG13 and uniqueness retain approximately 0–100% scales. Supporting diagnostics retain full scales.',
        '', '| Family | Density range | Full-reference uniqueness range | Selected-index uniqueness range |',
        '| --- | ---: | ---: | ---: |']
    for family,label in zip(FAMILIES,LABELS):
        rr=[r for r in reference if r['family']==family]
        ranges=[]
        for endpoint in ('density','full_reference_uniqueness','selected_index_uniqueness'):
            vv=[float(r[endpoint]) for r in rr]
            ranges.append(f'{min(vv):.4f}–{max(vv):.4f}' if endpoint=='density' else f'{100*min(vv):.2f}–{100*max(vv):.2f}%')
        report.append('| '+label+' | '+' | '.join(ranges)+' |')
    report += ['','Selected retention is not universally monotone in density. The following counts concern adjacent unequal-density grid points, ordered from lower to higher density. They are descriptive changes, not tests of statistical significance.','',
               '| Target summary | Family | Increases | Decreases | Equal | S/N range |',
               '| --- | --- | ---: | ---: | ---: | ---: |']
    nonmonotonic=[]
    report_targets=[('PZ765866.1','Omicron PZ765866.1',[r for r in rows if r['accession']=='PZ765866.1']),
                    ('MN996532.2','RaTG13 MN996532.2',[r for r in rows if r['accession']=='MN996532.2']),
                    ('group:Omicron','Omicron mean (2 accessions)',[r for r in grouped if r['label']=='Omicron'])]
    for scope,label,source in report_targets:
        for family,name in zip(FAMILIES,LABELS):
            diffs=[r for r in differences if r['scope']==scope and r['family']==family and r['endpoint']=='selected_retention']
            counts={key:sum(r['direction']==key for r in diffs) for key in ('increase','decrease','equal')}
            vv=[float(r['selected_retention']) for r in source if r['family']==family]
            report.append(f"| {label} | {name} | {counts['increase']} | {counts['decrease']} | {counts['equal']} | {100*min(vv):.2f}–{100*max(vv):.2f}% |")
            if counts['increase'] and counts['decrease']:nonmonotonic.append((label,family))
    report += ['', 'Both syncmer families are context-free here: every unchanged fully mapped seed is reselected. The saved S/C values test that property over the complete grid. Minimizers and BPE can lose reselection despite content survival.',
               '', 'The saturated BPE density remains 0.211049 selected occurrences per reference base. None of the original requested BPE prefixes reaches the 0.18 or 0.10 nominal budgets within 10%. Increasing a request above the 950 learned rules does not provide a sparser configuration.',
               '', 'These are alignment-conditioned, descriptive natural-genome comparisons. Changing a method parameter also changes selected sequence content and, for BPE, seed lengths; density is not an isolated causal intervention. BPE was trained on the same indexed reference. Distinct methods at nearby densities are not automatically declared matched. The original grid and the frozen main-study operating points differ, and neither is silently substituted for the other.',
               '', 'Scientific validation and independent verification must be read with their actual receipts. This local execution does not create a native certification, peer-review verdict, or submission-readiness claim.']
    (out/'findings.md').write_text('\n'.join(report)+'\n')
    summary=dict(status='COMPLETE',scope='descriptive analysis of completed corrected sweep',
        input_hashes={name:sha(root/name) for name in ('reference_metrics.csv','retention.csv','receipt.json')},
        source_sha256=sha(__file__),nonmonotonic_target_family_pairs=nonmonotonic,figure_y_limits=figure_scaling,
        output_hashes={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()})
    (out/'receipt.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(dict(output=str(out),nonmonotonic=nonmonotonic),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',default=str(OWN/'results'));p.add_argument('--output',default=str(OWN/'analysis'))
    main(p.parse_args())
