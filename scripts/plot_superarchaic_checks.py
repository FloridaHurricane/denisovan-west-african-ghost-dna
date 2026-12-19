import json, pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
OUT='/workspace/ghost-dna/catalog/superarchaic_overlap'
S=pd.read_csv(f'{OUT}/superarchaic_inversions_genes_34.tsv',sep='\t')
J=json.load(open(f'{OUT}/summary_superarchaic_checks.json'))
S['short']=S.chrom.str.replace('chr','c')+':'+S.hg19_start.map(lambda v:f'{v/1e6:.2f}M')
S['_c']=S.chrom.str[3:].astype(int)
S=S.sort_values(['_c','hg19_start']).reset_index(drop=True)
fig=plt.figure(figsize=(17,14))
gs=fig.add_gridspec(2,2,height_ratios=[1.7,1],hspace=0.38,wspace=0.22)
fig.suptitle('Skeptic checks on our 34 Denisovan-looking African stretches   (Untested hypothesis)',fontsize=17,fontweight='bold',y=0.975)
fig.text(0.5,0.935,'Do they line up with published "super-archaic" spots? Are they flipped DNA chunks, repeated DNA, or immune genes?',ha='center',fontsize=12)

# Panel A: map
ax=fig.add_subplot(gs[0,:])
n=len(S); y=np.arange(n)
def col(direct, near):
    return ['#c0392b' if d else ('#f0ad4e' if m else '#d9d9d9') for d,m in zip(direct,near)]
checks=[
 ('Overlaps TRACE\nsuper-archaic calls', S.trace_SUPER_any_bp>0, (S.trace_SUPER_nearest_bp_same_chrom>=0)&(S.trace_SUPER_nearest_bp_same_chrom<=50000)),
 ('Overlaps Oceanian\nDenisovan-labelled tracts', S.trace_OCN_DEN_bp>0, pd.Series([False]*n)),
 ('Overlaps Hubisz 2020\npartial super-archaic list', S.hubisz2020_S1_SupDen_partial_bp>0, (S.hubisz2020_S1_nearest_bp>=0)&(S.hubisz2020_S1_nearest_bp<=50000)),
 ('Flipped DNA chunk\n(inversion)', S.inversion_overlap=='direct', S.inversion_overlap=='within_50kb'),
 ('Repeated DNA\n(segmental duplication)', S.segdup_overlap=='direct', S.segdup_overlap=='within_50kb'),
]
for j,(name,d,m) in enumerate(checks):
    ax.barh(y, 0.8, left=j, color=col(d.values, m.values), height=0.8, edgecolor='white')
# gene class column
gc={'intergenic':'#a6cee3','intronic':'#6baed6','exonic (coding)':'#2171b5','exonic (non-coding exon / UTR)':'#4292c6'}
j=len(checks)
ax.barh(y,0.8,left=j,color=[gc[g] for g in S.gene_class],height=0.8,edgecolor='white')
labels=[c[0] for c in checks]+['Where it sits\nrelative to genes']
ax.set_xticks([k+0.4 for k in range(len(labels))]); ax.set_xticklabels(labels,fontsize=10.5)
ax.xaxis.tick_top()
yl=[]
for _,r in S.iterrows():
    tag=''
    star='* ' if r.papuan_shared else '   '
    yl.append(star+r.short+tag)
ax.set_yticks(y); ax.set_yticklabels(yl,fontsize=9)
for t,( _,r) in zip(ax.get_yticklabels(),S.iterrows()):
    if r.is_blockD_window or 'chr13_105866000' in r.id: t.set_fontweight('bold')
ax.invert_yaxis(); ax.set_xlim(0,len(labels)+1.25)
for k,r in S.iterrows():
    tag='chr10 Block D' if r.is_blockD_window else ('chr13 hot-spot stretch' if 'chr13_105866000' in r.id else '')
    if tag: ax.annotate(tag, xy=(len(labels)+0.02,k), xytext=(len(labels)+0.12,k), va='center', fontsize=10, fontweight='bold', arrowprops=dict(arrowstyle='->',lw=1))
for sp in ax.spines.values(): sp.set_visible(False)
ax.tick_params(length=0)
leg=[Patch(color='#c0392b',label='direct overlap'),Patch(color='#f0ad4e',label='not overlapping, but within 50 kb'),Patch(color='#d9d9d9',label='no overlap'),
     Patch(color='#a6cee3',label='gene: between genes'),Patch(color='#6baed6',label='gene: inside a gene, not in an exon'),Patch(color='#2171b5',label='gene: touches a protein-coding exon'),Patch(color='#4292c6',label='gene: touches a non-coding exon')]
ax.legend(handles=leg,loc='upper center',bbox_to_anchor=(0.5,-0.015),ncol=4,fontsize=10,frameon=False)
ax.set_title('Each row is one stretch (hg19 position).  * = one of the 7 stretches also carried by Papuans',fontsize=11,loc='left',pad=34)

# Panel B: counts
ax=fig.add_subplot(gs[1,0])
T=J['trace_super_archaic']['permutations']
items=[
 ('TRACE super-archaic\ncalls: direct overlap', int((S.trace_SUPER_any_bp>0).sum()), T['SUPER_combined_any_overlap']['all_34']['null_mean_stretches'], T['SUPER_combined_any_overlap']['all_34']['p_enrichment']),
 ('TRACE super-archaic\ncalls: within 50 kb', J['trace_super_archaic']['counts']['all34_within_50kb_SUPER'], T['SUPER_combined_within_50kb']['all_34']['null_mean_stretches'], T['SUPER_combined_within_50kb']['all_34']['p_enrichment']),
 ('Oceanian Denisovan-\nlabelled tracts: overlap', int((S.trace_OCN_DEN_bp>0).sum()), T['OCN_DEN_any_overlap']['all_34']['null_mean_stretches'], T['OCN_DEN_any_overlap']['all_34']['p_enrichment']),
 ('Oceanian Denisovan-labelled\ntracts: 7 Papuan-shared only', int(((S.trace_OCN_DEN_bp>0)&S.papuan_shared).sum()), T['OCN_DEN_any_overlap']['papuan_shared_7']['null_mean_stretches'], T['OCN_DEN_any_overlap']['papuan_shared_7']['p_enrichment']),
]
x=np.arange(len(items)); w=0.38
ax.bar(x-w/2,[i[1] for i in items],w,color='#34495e',label='observed stretches')
ax.bar(x+w/2,[i[2] for i in items],w,color='#bdc3c7',label='average for randomly shifted stretches')
for k,i in enumerate(items):
    ax.text(k-w/2,i[1]+0.1,str(i[1]),ha='center',fontsize=11,fontweight='bold')
    ax.text(k+w/2,i[2]+0.1,f'{i[2]:.2f}',ha='center',fontsize=10)
    ax.text(k,-1.3,f'p = {i[3]:.3f}' if i[3]>=0.001 else 'p < 0.001',ha='center',fontsize=10)
ax.set_xticks(x); ax.set_xticklabels([i[0] for i in items],fontsize=9.5)
ax.set_ylim(-2.6,max(9,max(i[1] for i in items)+1.5)); ax.set_ylabel('number of stretches',fontsize=10)
ax.set_title('Overlap counts vs random placement (2,000 random shifts per test)',fontsize=11.5,loc='left')
ax.legend(fontsize=9.5,frameon=False,loc='upper left')
ax.text(0.0,-0.33,'p = how often random placement gives at least as many overlaps as observed',transform=ax.transAxes,fontsize=9,style='italic')

# Panel C: text summary
ax=fig.add_subplot(gs[1,1]); ax.axis('off')
I=J['inversions']; D=J['segmental_duplications']; Gn=J['genes']; H=J['hubisz2020']['partial_lists']
gcl=Gn['class_counts']
lines=[
 ('Super-archaic overlap', True),
 (f"TRACE super-archaic calls (about {J['trace_super_archaic']['info']['SUPER_combined_union_bp']/1e6:.1f} Mb total): 0 of 34 overlap, 0 of 34 within 50 kb", False),
 ("chr13 hot-spot stretch: nearest TRACE super-archaic call is ~28 Mb away", False),
 ("chr10 Block D: nearest TRACE super-archaic call is ~58 Mb away", False),
 (f"Hubisz 2020 full tracts: could not be downloaded (host returned 403).", False),
 (f"Hubisz 2020 partial list ({H['S1_regions']} regions): {H['all34_overlap_S1']} of 34 overlap", False),
 ('', False),
 ('Flipped or repeated DNA', True),
 (f"Inversions (1000 Genomes, {I['n_inversions']}): {I['all34_direct']} of 34 overlap; {I['all34_within_50kb_only']} have one within 50 kb", False),
 (f"Repeated DNA (UCSC segmental duplications): {D['all34_direct']} of 34 overlap; {D['all34_within_50kb_only']} have one within 50 kb", False),
 ("chr13 hot-spot stretch and chr10 Block D: no inversion or repeat overlap, none within 50 kb", False),
 ('', False),
 ('Genes', True),
 (f"Between genes: {gcl.get('intergenic',0)}   inside a gene, not exon: {gcl.get('intronic',0)}   touches an exon: {gcl.get('exonic (coding)',0)+gcl.get('exonic (non-coding exon / UTR)',0)}", False),
 (f"In the HLA/MHC immune region: {Gn['mhc_region_hits']} of 34", False),
 ("Only immune-family gene nearby: CXCL16, ~17 kb from chr17:4.59 Mb", False),
]
yy=1.0
for t,h in lines:
    ax.text(0.0,yy,t,fontsize=11.5 if h else 10.5,fontweight='bold' if h else 'normal',va='top',transform=ax.transAxes)
    yy-=0.062 if t else 0.03
fig.text(0.01,-0.035,'Sources: TRACE (Zhang et al. 2026, Science, doi:10.1126/science.aef8874; data Zenodo doi:10.5281/zenodo.19685110, CC-BY-4.0); Hubisz et al. 2020 PLOS Genetics doi:10.1371/journal.pgen.1008895 (S1/S2 Tables); '
         '1000 Genomes phase 3 SV map; UCSC hg19 genomicSuperDups and refGene. "Denisovan-looking DNA" = African stretches that closely match the Denisovan genome.',fontsize=8.5,color='#444444')
fig.savefig(f'{OUT}/superarchaic_skeptic_checks.png',dpi=130,bbox_inches='tight')
print('saved')
