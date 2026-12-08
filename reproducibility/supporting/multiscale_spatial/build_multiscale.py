"""Derive spatial summaries/figures from immutable final saved outcomes.

No seed selection, model fitting, realignment, or inferential statistics.
Run with --output-dir to reproduce separately. Coordinates are 0-based half-open.
"""
from pathlib import Path
from collections import defaultdict
import argparse, csv, gzip, hashlib, json, math, os, re, sys
os.environ.setdefault('MPLCONFIGDIR', '/tmp/cgs-multiscale-mpl')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
BASE = ROOT / 'outputs/final'
REF = 'NC_045512.2'
OMI = 'PZ765866.1'
RAT = 'MN996532.2'
IDS = ['near021_bpe', 'near021_minimizer_k5', 'near021_minimizer_k21',
       'near021_open_syncmer', 'near021_closed_syncmer']
LABELS = ['BPE', 'Minimizer k=5', 'Minimizer k=21', 'Open syncmer k=21', 'Closed syncmer k=21']
COLORS = {'selected_survives': '#777777', 'content_lost': '#c33138',
          'content_survives_not_reselected': '#0077bb'}
EVENT_COLORS = {'substitution': '#454545', 'internal_deletion': '#c33138',
                'internal_insertion': '#008a75', 'terminal_reference_unaligned': '#aaaaaa'}

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p, x): p.write_text(json.dumps(x, indent=2, sort_keys=True) + '\n')
def readcsv(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def writecsv(p, data):
    assert data, str(p)
    with p.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
def fasta(p):
    out = {}; acc = None
    for line in p.read_text().splitlines():
        if line.startswith('>'): acc = line[1:].split()[0]; out[acc] = ''
        elif line: out[acc] += line.strip().upper()
    return out
def gb_records(p):
    out = {}
    for b in p.read_text().split('\n//'):
        m = re.search(r'^VERSION\s+(\S+)', b, re.M)
        if not m: continue
        features = []
        for f in re.finditer(r'^     (\S+)\s+(.*)\n((?: {21}.*\n)*)', b, re.M):
            qualifiers = {q[0]: re.sub(r'\s+', '', q[1]) if q[0]=='translation' else re.sub(r'\s+', ' ', q[1])
                          for q in re.findall(r'/([a-zA-Z_]+)="([^"]*)"', f[3])}
            features.append(dict(type=f[1], location=f[2], qualifiers=qualifiers))
        out[m[1]] = dict(sequence=''.join(re.findall('[a-zA-Z]+', b.split('\nORIGIN', 1)[1])).upper(), features=features)
    return out
def simple_interval(location):
    m = re.fullmatch(r'(\d+)\.\.(\d+)', location)
    if not m: raise ValueError('Unsupported gene interval: '+location)
    return int(m[1])-1, int(m[2])
def status(row):
    return 'selected_survives' if row['selected_surviving'] else 'content_survives_not_reselected' if row['content_surviving'] else 'content_lost'
def counts(rows):
    n = len(rows); c = sum(r['content_surviving'] for r in rows); s = sum(r['selected_surviving'] for r in rows)
    assert 0 <= s <= c <= n
    return dict(baseline_count=n, content_surviving=c, selected_surviving=s,
                content_lost=n-c, content_survives_not_reselected=c-s, selected_lost=n-s,
                content_retention=c/n if n else '', selected_retention=s/n if n else '',
                conditional_reselection=s/c if c else '', content_loss=(n-c)/n if n else '',
                selected_loss=(n-s)/n if n else '')

def annotation_and_deletion(records, align, tracks, rule):
    ref = records[REF]; query = records[OMI]; genes = []
    for f in ref['features']:
        if f['type'] != 'gene': continue
        a,b = simple_interval(f['location'])
        genes.append(dict(accession=REF, gene=f['qualifiers']['gene'], reference_start=a, reference_end=b,
                          genbank_location_1based_inclusive=f['location'], source='NCBI exact-version GenBank gene feature'))
    sg = next(x for x in genes if x['gene']=='S')
    assert [sg['reference_start'], sg['reference_end']] == rule['S_interval']
    rs = next(x for x in ref['features'] if x['type']=='CDS' and x['qualifiers'].get('gene')=='S')
    qs = next(x for x in query['features'] if x['type']=='CDS' and x['qualifiers'].get('gene')=='S')
    a, b = align[REF], align[OMI]
    assert len(a)==len(b) and a.replace('-','')==ref['sequence'] and b.replace('-','')==query['sequence']
    rpos = -1; qpos = -1; mapping = {}; cols = {}
    for j,(x,y) in enumerate(zip(a,b)):
        if x!='-': rpos += 1
        if y!='-': qpos += 1
        if x!='-': mapping[rpos] = qpos if y!='-' else -1; cols[rpos] = j
    # Inspect the reference codons for residues 69 and 70; select overlapping
    # saved internal-deletion events, independently checking alignment columns.
    residue_a = sg['reference_start']+68*3; residue_b = sg['reference_start']+70*3
    dels = [e for e in tracks if e['accession']==OMI and e['kind']=='internal_deletion'
            and e['reference_start']<residue_b and e['reference_end']>residue_a]
    if len(dels)!=1: raise ValueError('69/70 deletion absent or ambiguous; revise evidence annotation, do not assume it')
    d = dels[0]; da,db = d['reference_start'],d['reference_end']
    assert all(mapping[p]==-1 for p in range(da,db)) and mapping[da-1]>=0 and mapping[db]>=0
    assert mapping[db] == mapping[da-1]+1
    lo,hi = da-20,db+20
    rt = rs['qualifiers']['translation']; qt = qs['qualifiers']['translation']
    # Verify exact annotated translations are consistent with each CDS sequence.
    bases='TCAG'; aas='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
    code=dict(zip((x+y+z for x in bases for y in bases for z in bases),aas))
    for rec,cds in [(ref,rs),(query,qs)]:
        ca,cb=simple_interval(cds['location']); seq=rec['sequence'][ca:cb]
        assert ''.join(code[seq[i:i+3]] for i in range(0,len(seq),3)).rstrip('*')==cds['qualifiers']['translation']
    # Local protein correspondence is supported by exact flanking strings.
    # The preceding A67V substitution remains visible rather than treating
    # the nucleotide deletion as codon-aligned.
    assert rt[68:70]=='HV' and rt[70:85]==qt[68:83]
    assert rt[60:66]==qt[60:66] and rt[67]==qt[67]=='I'
    ev = dict(status='verified deletion overlapping reference S H69/V70 codons', reference_accession=REF,
        query_accession=OMI, reference_gene_location_1based_inclusive=rs['location'], query_gene_location_1based_inclusive=qs['location'],
        reference_interval_0based_halfopen=[da,db], reference_interval_1based_inclusive=[da+1,db],
        deleted_reference_sequence=ref['sequence'][da:db], deleted_bases=db-da,
        query_junction_0based= mapping[db], query_left_flank_0based=mapping[da-1],
        reference_context_interval_0based_halfopen=[lo,hi], reference_aligned_context=a[cols[lo]:cols[hi-1]+1],
        query_aligned_context=b[cols[lo]:cols[hi-1]+1],
        query_context_0based_halfopen=[mapping[lo],mapping[hi-1]+1],
        reference_H69_V70_codon_interval_0based_halfopen=[residue_a,residue_b],
        reference_H69_V70_codon_sequence=ref['sequence'][residue_a:residue_b],
        reference_protein_residues_61_85=rt[60:85], query_protein_residues_61_83=qt[60:83],
        protein_correspondence='Reference H69/V70 are absent between matched I68 and S71; A67V also occurs. Nucleotide gap crosses codon boundaries and is not the same interval as complete H69/V70 codons.',
        annotation_basis='GenBank gene/CDS coordinates and exact translated sequences; deletion coordinates from frozen mutation_tracks checked against saved independent MAFFT replay alignment',
        genbank_explicit_deletion_feature=False, limitation='Descriptive sequence/alignment correspondence only; no assay, clinical, causal, or mapping-failure conclusion')
    return genes,ev

def event_strip(ax, tracks, accession, lo, hi, y, height=.25):
    for kind,offset in [('substitution',0),('internal_deletion',height+.09),('internal_insertion',height+.09)]:
        ev=[e for e in tracks if e['accession']==accession and e['kind']==kind and e['reference_start']<hi and e['reference_end']>=lo]
        for e in ev:
            a,b=e['reference_start'],e['reference_end']
            if kind=='substitution' or a==b: ax.vlines(a,y+offset,y+offset+height,color=EVENT_COLORS[kind],lw=.6)
            else: ax.add_patch(Rectangle((a,y+offset),b-a,height,color=EVENT_COLORS[kind],lw=0))
    for e in tracks:
        if e['accession']==accession and e['kind']=='terminal_reference_unaligned':
            ax.add_patch(Rectangle((e['reference_start'],y),e['reference_end']-e['reference_start'],height*2+.09,color='#aaaaaa',lw=0))

def clean(ax):
    ax.spines[['top','right','left']].set_visible(False); ax.tick_params(axis='y',length=0)

def gene_panel(ax, genes):
    for i,g in enumerate(genes):
        a,b=g['reference_start'],g['reference_end']; lane=0 if b-a>900 else (i%3)+1
        y=.1+lane*.24
        ax.add_patch(Rectangle((a,y),b-a,.16,color='#237eab' if g['gene']=='S' else '#9cb5c5',lw=0))
        if b-a>900: ax.text((a+b)/2,y+.2,g['gene'],ha='center',va='bottom',fontsize=10)
        else:
            # Preserve exact gene spans; leader labels spread over right margin.
            labelx=24000+(i-2)*700
            ax.annotate(g['gene'],xy=((a+b)/2,y+.08),xytext=(labelx,1.05+(i%3)*.29),ha='center',fontsize=9,
                        arrowprops=dict(arrowstyle='-',lw=.55,color='#596975'))
    ax.set_xlim(0,29903);ax.set_ylim(0,1.8);ax.axis('off')
    ax.set_title('A  Reference genes · NC_045512.2 · S = [21,562, 25,384)',loc='left',weight='bold',pad=10)

def genome_panel(ax, accession, bins, tracks, letter):
    mat=[]; edges=None
    for cfg in IDS:
        rr=sorted([r for r in bins if r['accession']==accession and r['config_id']==cfg],key=lambda r:r['bin_start'])
        ed=[r['bin_start'] for r in rr]+[rr[-1]['bin_end']]
        assert len(rr)==60 and (edges is None or edges==ed);edges=ed
        mat.append([r['selected_loss'] if r['baseline_count'] else math.nan for r in rr])
    mesh=ax.pcolormesh(edges,np.arange(6),np.ma.masked_invalid(mat),cmap='YlOrRd',vmin=0,vmax=1,rasterized=False)
    event_strip(ax,tracks,accession,0,29903,-.85)
    ax.add_patch(Rectangle((21562,0),25384-21562,5,fill=False,edgecolor='#237eab',lw=1.3))
    ax.add_patch(Rectangle((22500,0),500,5,fill=False,edgecolor='#111111',lw=1.0,linestyle='--'))
    ax.set_ylim(5,-1.05); ax.set_xlim(0,29903)
    ax.set_yticks(np.arange(5)+.5, LABELS);ax.set_xticks(np.arange(0,30001,5000))
    ax.set_xticklabels(['0','5','10','15','20','25','30']);ax.set_xlabel('Reference position (kb; 0-based)')
    name='Omicron' if accession==OMI else 'RaTG13'
    ax.set_title(f'{letter}  {name} · {accession} · 500-nt start bins',loc='left',weight='bold',pad=10)
    focus=next(r for r in bins if r['accession']==accession and r['config_id']=='near021_minimizer_k21' and r['bin_start']==22500)
    ax.text(.995,1.08,f'Post hoc k=21 maximum: {focus["selected_lost"]}/{focus["baseline_count"]} lost ({focus["selected_loss"]:.1%})',
            transform=ax.transAxes,ha='right',fontsize=10)
    clean(ax);return mesh

def seed_panel(ax,rows,tracks,lo,hi,deletion,letter,zoom=False):
    da,db=deletion['reference_interval_0based_halfopen']
    ax.axvspan(da,db,color='#c33138',alpha=.14,lw=0)
    for i,cfg in enumerate(IDS):
        rr=sorted([r for r in rows if r['accession']==OMI and r['config_id']==cfg and r['aligned_support']
                   and r['reference_start']<hi and r['reference_start']+r['seed_length']>lo
                   and (zoom or r['reference_start']>=lo)],key=lambda r:r['reference_start'])
        lanes=[]; intervals=[]
        for r in rr:
            a=r['reference_start'];b=a+r['seed_length'];lane=next((j for j,e in enumerate(lanes) if e<=a),len(lanes))
            if lane==len(lanes):lanes.append(b)
            else:lanes[lane]=b
            intervals.append((r,lane))
        segs=[];colors=[]
        for r,lane in intervals:
            y=i+.14+.72*(lane+.5)/len(lanes)
            segs.append([(r['reference_start'],y),(r['reference_start']+r['seed_length'],y)])
            colors.append(COLORS[status(r)])
        ax.add_collection(LineCollection(segs,colors=colors,linewidths=1.0 if zoom else .75))
        if zoom:
            ax.scatter([s[0][0] for s in segs],[s[0][1] for s in segs],c=colors,s=7,marker='|',linewidths=.7)
        ax.axhline(i+1,color='#dddddd',lw=.5)
    event_strip(ax,tracks,OMI,lo,hi,-.85)
    ax.set_ylim(5,-1.05);ax.set_xlim(lo,hi);ax.set_yticks(np.arange(5)+.5,LABELS)
    if zoom:
        ax.set_xticks([21740,21760,21780,21800])
        ax.set_title(f'{letter}  Verified deletion context · [{da:,}, {db:,}) · {deletion["deleted_reference_sequence"]}',loc='left',weight='bold',pad=12)
        ax.set_xlabel('Reference position (nt; 0-based) · horizontal segments show complete seed spans')
    else:
        ax.set_title(f'{letter}  Omicron Spike · individual eligible baseline seeds · full-span outcomes',loc='left',weight='bold',pad=12)
        ax.set_xlabel('Reference position (nt; 0-based) · one horizontal segment per seed; overlaps use separate lanes')
    clean(ax)

def figure(out,genes,bins,tracks,rows,deletion,compact=False):
    plt.rcParams.update({'font.size':11, 'axes.titlesize':12, 'pdf.fonttype':42, 'ps.fonttype':42,
                         'svg.hashsalt':'multiscale-spatial-v1'})
    fig=plt.figure(figsize=(15,13.0 if compact else 17.2))
    gs=fig.add_gridspec(4 if compact else 5,1,height_ratios=[1.0,2.4,2.4,3.2]+([] if compact else [2.8]),hspace=.72)
    gene_panel(fig.add_subplot(gs[0]),genes)
    genome_panel(fig.add_subplot(gs[1]),OMI,bins,tracks,'B')
    mesh=genome_panel(fig.add_subplot(gs[2]),RAT,bins,tracks,'C')
    seed_panel(fig.add_subplot(gs[3]),rows,tracks,21562,25384,deletion,'D')
    if not compact:seed_panel(fig.add_subplot(gs[4]),rows,tracks,21735,21805,deletion,'E',zoom=True)
    fig.subplots_adjust(left=.17,right=.89,top=.94,bottom=.15 if compact else .12)
    cax=fig.add_axes([.905,.48 if compact else .55,.013,.18]);cb=fig.colorbar(mesh,cax=cax,ticks=[0,.5,1])
    cb.ax.set_yticklabels(['0%','50%','100%']);cb.set_label('Selected-seed loss (N − S) / N',labelpad=8)
    handles=[Line2D([],[],color=COLORS[k],lw=2,label=v) for k,v in [
        ('selected_survives','Selected survives'),('content_survives_not_reselected','Content survives; not reselected'),('content_lost','Content lost')]]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.54,.056),ncol=3,frameon=False,fontsize=11)
    fig.text(.17,.043,'Mutation strips: upper = substitutions; lower = deletions (red) / insertions (green); gray = terminally unsupported.',fontsize=10)
    fig.text(.17,.028,'Shared 0–100% scale. Blue outline = S; dashed outline = post hoc [22,500, 23,000). Eligibility: aligned support.',fontsize=10)
    fig.text(.17,.013,'Frozen primary settings: BPE requested cap 1,024 / 950 learned merges; minimizers w=9; open s=17,t=2; closed s=12.',fontsize=10)
    fig.suptitle('Natural-genome seed retention across reference, gene, and deletion scales',fontsize=16,x=.17,ha='left',y=.983)
    name='multiscale_spatial_compact' if compact else 'multiscale_spatial_full'
    fig.canvas.draw();renderer=fig.canvas.get_renderer();w,h=fig.canvas.get_width_height()
    textitems=[t for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text().strip()]
    outside=[]
    for t in textitems:
        bb=t.get_window_extent(renderer)
        if bb.x0 < -1 or bb.y0 < -1 or bb.x1>w+1 or bb.y1>h+1:outside.append(dict(text=t.get_text(),bounds=list(bb.bounds)))
    dump(out/(name+'_layout.json'),dict(outside_canvas=outside,font_sizes_pt=sorted(set(t.get_fontsize() for t in textitems)),rasterized_artists=False))
    assert not outside, outside
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'build_multiscale.py'})
    fig.savefig(out/(name+'.svg'),metadata={'Date':None,'Creator':'build_multiscale.py'})
    fig.savefig(out/(name+'.png'),dpi=180)
    plt.close(fig)

def save_main(fig,out,name):
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_fontsize()<11:t.set_fontsize(11)
    fig.canvas.draw(); renderer=fig.canvas.get_renderer();w,h=fig.canvas.get_width_height()
    outside=[];sizes=[]
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text().strip():continue
        sizes.append(t.get_fontsize()); bb=t.get_window_extent(renderer)
        if bb.x0 < -1 or bb.y0 < -1 or bb.x1>w+1 or bb.y1>h+1:outside.append(dict(text=t.get_text(),bounds=list(bb.bounds)))
    dump(out/(name+'_layout.json'),dict(outside_canvas=outside,font_sizes_pt=sorted(set(sizes)),native_width_inches=6.5,rasterized_artists=False))
    assert not outside, outside
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'build_multiscale.py'})
    fig.savefig(out/(name+'.svg'),metadata={'Date':None,'Creator':'build_multiscale.py'})
    fig.savefig(out/(name+'.png'),dpi=220);plt.close(fig)

def manuscript_figures(out,genes,bins,tracks,rows,deletion):
    short=['BPE','Min. 5','Min. 21','Open 21','Closed 21']
    fig=plt.figure(figsize=(6.5,8.0));gs=fig.add_gridspec(3,1,height_ratios=[1.5,2.2,2.2],hspace=.65)
    fig.subplots_adjust(left=.17,right=.98,top=.95,bottom=.22)
    ax=fig.add_subplot(gs[0]);ax.set_xlim(0,29903);ax.set_ylim(0,3.7);ax.axis('off')
    for i,g in enumerate(genes):
        a,b=g['reference_start'],g['reference_end'];y=2.15+(i%2)*.32
        ax.add_patch(Rectangle((a,y),b-a,.23,color='#237eab' if g['gene']=='S' else '#9cb5c5',lw=0))
        if i<2:ax.text((a+b)/2,y+.3,g['gene'],ha='center',va='bottom',fontsize=11)
        else:
            xx=24200+(i-2)*650
            ax.annotate(str(i-1),xy=((a+b)/2,y+.1),xytext=(xx,3.1+(i%2)*.43),ha='center',fontsize=11,
                        arrowprops=dict(arrowstyle='-',lw=.5))
    ax.text(0,1.30,'1 ORF3a   2 E   3 M   4 ORF6   5 ORF7a',fontsize=11)
    ax.text(0,.52,'6 ORF7b   7 ORF8   8 N   9 ORF10',fontsize=11)
    ax.set_title('A  Reference genes · NC_045512.2',loc='left',weight='bold',fontsize=12,pad=10)
    for i,acc in enumerate([OMI,RAT]):
        ax=fig.add_subplot(gs[i+1]);mesh=genome_panel(ax,acc,bins,tracks,'BC'[i])
        for t in list(ax.texts):t.remove()
        ax.set_title(('B  Omicron · '+OMI) if i==0 else ('C  RaTG13 · '+RAT),loc='left',weight='bold',fontsize=12,pad=7)
        ax.set_yticklabels(short);ax.set_xlabel('Reference position (kb; 0-based)',fontsize=11)
    cax=fig.add_axes([.24,.135,.66,.018]);cb=fig.colorbar(mesh,cax=cax,orientation='horizontal',ticks=[0,.5,1])
    cb.ax.set_xticklabels(['0%','50%','100%']);cb.set_label('Selected-seed loss (N − S) / N',fontsize=11,labelpad=3)
    fig.text(.17,.055,'Upper strip: substitutions. Lower: internal indels.',fontsize=11)
    fig.text(.17,.028,'Blue outline: S. Dashed: post hoc [22,500, 23,000).',fontsize=11)
    save_main(fig,out,'manuscript_genome_context')
    fig=plt.figure(figsize=(6.5,7.5));gs=fig.add_gridspec(2,1,height_ratios=[1.2,1],hspace=.57)
    fig.subplots_adjust(left=.17,right=.98,top=.92,bottom=.20)
    for i,(lo,hi) in enumerate([(21562,25384),(21735,21805)]):
        ax=fig.add_subplot(gs[i]);seed_panel(ax,rows,tracks,lo,hi,deletion,'AB'[i],zoom=bool(i))
        for t in list(ax.texts):t.remove()
        ax.set_title('A  Omicron Spike · individual seed spans' if i==0 else 'B  Verified 6-nt deletion · [21,764, 21,770)',
                     fontsize=12,loc='left',weight='bold',pad=10)
        ax.set_yticklabels(short)
        if i==0:
            ax.set_xticks([22000,23000,24000,25000]);ax.set_xticklabels(['22','23','24','25'])
            ax.set_xlabel('Reference position (kb; 0-based)',fontsize=11)
        else:ax.set_xlabel('Reference position (nt; 0-based)',fontsize=11)
    handles=[Line2D([],[],color=COLORS[k],lw=2,label=v) for k,v in [('selected_survives','Selected survives'),
             ('content_survives_not_reselected','Content survives; not reselected'),('content_lost','Content lost')]]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.15,.045),ncol=1,frameon=False,fontsize=11,labelspacing=.4)
    fig.text(.17,.022,'Every segment is one eligible seed; overlaps use separate lanes.',fontsize=11)
    save_main(fig,out,'manuscript_spike_detail')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output-dir',type=Path,default=HERE/'derived');args=ap.parse_args()
    out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    rule=json.loads((HERE/'region_rule.json').read_text())
    assert rule['methods']==IDS and rule['S_interval']==[21562,25384]
    inputs=[HERE/'region_rule.json',BASE/'natural/map_seed_status.csv.gz',BASE/'natural/map_bins.csv',
            BASE/'natural/mutation_tracks.csv',BASE/'natural/retention.csv',BASE/'natural/receipt.json',
            BASE/'calibration/configs.json',BASE/'data/reference.fasta',
            ROOT/'data/annotations/ncbi_exact_versions.gb',
            ROOT/'data/annotations/source_retrieval_receipt.json',
            ROOT/'data/alignments/PZ765866.1.aln.fasta']
    before={str(p.relative_to(ROOT)):sha(p) for p in inputs}
    receipt=json.loads((BASE/'natural/receipt.json').read_text())
    for p in inputs:
        if p.parent==BASE/'natural' and p.name!='receipt.json':assert sha(p)==receipt['output_hashes'][p.name]
    configs={r['id']:r for r in json.loads((BASE/'calibration/configs.json').read_text())}
    assert all(configs[k]['primary'] for k in IDS)
    assert configs['near021_bpe']['requested_merges']==1024 and configs['near021_bpe']['merges']==950
    dump(out/'selected_configurations.json',[configs[k] for k in IDS])
    records=gb_records(inputs[-3]);assert sha(inputs[-3])==rule['annotation_file_sha256']
    assert fasta(BASE/'data/reference.fasta')[REF]==records[REF]['sequence']
    tracks=readcsv(BASE/'natural/mutation_tracks.csv')
    tracks=[dict(r,**{k:int(r[k]) for k in ['reference_start','reference_end','query_start','query_end']}) for r in tracks if r['accession'] in [OMI,RAT]]
    genes,deletion=annotation_and_deletion(records,fasta(inputs[-1]),tracks,rule)
    writecsv(out/'reference_genes.csv',genes);dump(out/'deletion_evidence.json',deletion)
    writecsv(out/'mutation_tracks.csv',tracks)
    rows=[]
    with gzip.open(BASE/'natural/map_seed_status.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            if r['accession'] in [OMI,RAT] and r['config_id'] in IDS:
                for k in ['reference_start','seed_length','query_start','content_surviving','selected_surviving','aligned_support']:r[k]=int(r[k])
                assert r['selected_surviving']<=r['content_surviving']
                assert records[REF]['sequence'][r['reference_start']:r['reference_start']+r['seed_length']]==r['text']
                rows.append(r)
    assert len({(r['accession'],r['config_id'],r['reference_start'],r['text']) for r in rows})==len(rows)
    eligible=[r for r in rows if r['aligned_support']]
    sourcebins={(r['accession'],r['config_id'],int(r['bin_start'])):r for r in readcsv(BASE/'natural/map_bins.csv') if r['view']=='aligned_support'}
    globalrows={(r['accession'],r['config_id']):r for r in readcsv(BASE/'natural/retention.csv') if r['view']=='aligned_support'}
    regional=[];bins=[];focus=[];overlap=[];da,db=deletion['reference_interval_0based_halfopen']
    for acc in [OMI,RAT]:
        for cfg in IDS:
            rr=[r for r in eligible if r['accession']==acc and r['config_id']==cfg]
            groups={'S':[r for r in rr if 21562<=r['reference_start']<25384],
                    'rest':[r for r in rr if not 21562<=r['reference_start']<25384], 'genome':rr}
            cs={region:counts(group) for region,group in groups.items()}
            for key in ['baseline_count','content_surviving','selected_surviving']:
                assert cs['S'][key]+cs['rest'][key]==cs['genome'][key]==int(globalrows[(acc,cfg)][key])
            for region,c in cs.items():regional.append(dict(accession=acc,config_id=cfg,region=region,view='aligned_support',**c))
            for a in range(0,29903,500):
                b=min(a+500,29903);c=counts([r for r in rr if a<=r['reference_start']<b]);old=sourcebins[(acc,cfg,a)]
                for key in ['baseline_count','content_surviving','selected_surviving']:assert c[key]==int(old[key])
                assert math.isclose(c['selected_loss'],float(old['selected_loss']),abs_tol=1e-14)
                bins.append(dict(accession=acc,config_id=cfg,view='aligned_support',bin_start=a,bin_end=b,**c))
            local=[r for r in bins if r['accession']==acc and r['config_id']==cfg];f=next(r for r in local if r['bin_start']==22500)
            focus.append(dict(accession=acc,config_id=cfg,focus_bin_start=22500,focus_bin_end=23000,
                              selected_lost=f['selected_lost'],baseline_count=f['baseline_count'],selected_loss=f['selected_loss'],
                              descending_rank=1+sum(r['selected_loss']>f['selected_loss'] for r in local),
                              ties=sum(r['selected_loss']==f['selected_loss'] for r in local),post_hoc=True))
            if acc==OMI:
                for r in rr:
                    if r['reference_start']<db and r['reference_start']+r['seed_length']>da:
                        overlap.append(dict(accession=acc,config_id=cfg,reference_start=r['reference_start'],reference_end=r['reference_start']+r['seed_length'],
                                            seed_length=r['seed_length'],text=r['text'],content_surviving=r['content_surviving'],selected_surviving=r['selected_surviving'],
                                            status=status(r),event_start=da,event_end=db))
    writecsv(out/'regional_retention.csv',regional);writecsv(out/'whole_genome_bins.csv',bins)
    writecsv(out/'posthoc_focus_bin.csv',focus);writecsv(out/'deletion_seed_overlaps.csv',overlap)
    individual=[dict(r,reference_end=r['reference_start']+r['seed_length'],status=status(r),region='S')
                for r in eligible if r['accession']==OMI and 21562<=r['reference_start']<25384]
    writecsv(out/'individual_spike_status.csv',individual)
    figure(out,genes,bins,tracks,rows,deletion);figure(out,genes,bins,tracks,rows,deletion,compact=True)
    manuscript_figures(out,genes,bins,tracks,rows,deletion)
    assert before=={str(p.relative_to(ROOT)):sha(p) for p in inputs}
    dump(out/'receipt.json',dict(status='derived; author independent verification pending',input_hashes=before,
         script_sha256=sha(Path(__file__)),python=sys.version,numpy=np.__version__,matplotlib=matplotlib.__version__,
         checks=dict(reference_matches_authoritative_GenBank=True,query_alignment_matches_authoritative_GenBank=True,
                     S_boundary_matches_reference_gene=True,CDS_translations_match_sequences=True,regional_partition_reconciles=True,
                     bins_reconcile_frozen_counts=True,inputs_unchanged=True,fullspan_saved_outcomes_used=True),
         scientific_scope='Descriptive reaggregation of two aligned natural genomes; no independent homology truth or causal/clinical/mapping conclusions.',
         output_hashes={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file() and p.name!='receipt.json'}))
    print(json.dumps(dict(output=str(out),regional_rows=len(regional),seed_rows=len(rows),spike_rows=len(individual),deletion=deletion),indent=2))

if __name__=='__main__': main()
