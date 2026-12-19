import pandas as pd, numpy as np, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=pd.read_csv('results/catalog203_trace_overlap.tsv',sep='\t')
J=json.load(open('results/classify_null.json')); BD=json.load(open('results/blockD_trace_detail.json')); S=json.load(open('results/sets_check.json'))
R['den_ge_34_15']=R.d_blk_ord>=34.15
def remaining(g,col,rule):
    if rule=='any': rm=int((g[col]>0).sum())
    else: rm=int((g[col]>=0.5).sum())
    return dict(removed=rm,remaining=int(len(g)-rm),n=int(len(g)))
groups={'Denisovan-looking_34':R.cat=='Denisovan-looking','Denisovan-looking_ge34.15_12':(R.cat=='Denisovan-looking')&R.den_ge_34_15,'Neanderthal-only_20':R.cat=='Neanderthal-only','both_15':R.cat=='both','neither_134':R.cat=='neither','ALL_203':R.cat.notna()}
sub={}
for col,lab in [('shared_all6_ghost_any1hap_frac','primary: TRACE ghost label in all 6 groups (>=1 haplotype each)'),
                ('shared_all6_ghost_2pct_frac','TRACE ghost label >=2% of haplotypes in all 6 groups'),
                ('shared_5_excl_OCN_ghost_any1hap_frac','sensitivity: ghost label in wAFR, eAFR, EUR, EAS, SAS (Oceania not required)'),
                ('anylabelafr_all6_any1hap_frac','sensitivity: any archaic label (Ghost/NEA/DEN) in all 6 groups')]:
    sub[col]=dict(definition=lab, **{gn:dict(any_overlap=remaining(R[m],col,'any'),ge50pct=remaining(R[m],col,'ge50')) for gn,m in groups.items()})
lift=dict(checked=203,consistent=199,notes=['34kb_afr10_ge50_chr12_132678000: end unmapped by pyliftover','20kb_afr10_ge42_chr22_50414000: start unmapped','34kb_afr10_ge50_chr12_132832000: start differs by 4.6 kb','34kb_afr10_ge50_chr7_70858000: end differs by 5.9 kb','catalog-stored hg38 coordinates (b38/e38) were used for all 203; block D exact coordinates lift exactly to hg38 64,664,651-64,698,911'])
summary=dict(
 title='TRACE (Zhang et al. 2026) Zenodo archive vs our 1000G AFR catalog of deep Africa-only stretches',
 status='UNTESTED HYPOTHESIS work (Hypothesis 1: subtract the shared-human ghost tracts and see what is left). Overlap only; not a rerun of the Durvasula & Sankararaman 2020 test.',
 date='2026-12-18 ET',
 sources=[
  'Zhang, Biddanda, Johnson, O\'Dushlaine, Moorjani 2026, Recovering signatures of archaic hominin introgression using ancestral recombination graphs (TRACE), Science 393, doi:10.1126/science.aef8874. Data: Zenodo "Trace_data", doi:10.5281/zenodo.19685110, file trace_zenodo.tar.gz, 1,761,202,686 bytes, md5 098206d1efcf48c446996398a34932be (verified), license CC-BY-4.0.',
  'Our catalog: /workspace/ghost-dna/catalog/results/catalog_full.tsv (34 Denisovan-looking, 20 Neanderthal-only, 15 both) + /workspace/ghost-dna/catalog/followup/results/check3b_neither_freq.jsonl (134 verified deep "neither"), coordinates hg19 pos0/pos1 and hg38 b38/e38.',
  'Liftover check: UCSC hg19ToHg38.over.chain.gz via pyliftover 0.4.'],
 download=dict(log='download.log',bytes=1761202686,md5_ok=True,note='first curl was interrupted at 178,020,352 bytes and resumed with curl -C -; tarball deleted after selective extraction and gzip integrity check'),
 archive=dict(
  genome_build='GRCh38/hg38 (files named *.hg38.*; hg38.chrom.sizes; centromeres_grch38; deserts README says hg38)',
  chromosomes='22 autosomes only; no chrX',
  top_level=['README.md','data/tables/ (per-haplotype archaic tract calls)','data/peaks/ (deserts and enrichment peaks, hg38)','data/metadata/ (hg38 sizes, SINGER exclude regions, strict mask, deserts, gencode)','data/sample_info/ (ARG node ID to sample/population)','data/images/ (per-window frequency CSVs for figure regions)','for_plotting/ (simulation model outputs, trace_t31500_nea, sample_info)'],
  tables={'trace_t15000_wafr.csv.gz':'75,652 tracts, 216 haplotypes (YRI; manuscript label wAFR)','trace_t15000_eafr.csv.gz':'55,671 tracts, 198 haplotypes (LWK; eAFR)','trace_t15000_eur.csv.gz':'68,924 tracts, 182 haplotypes (GBR)','trace_t15000_eas.csv.gz':'83,915 tracts, 206 haplotypes (CHB)','trace_t15000_sas.csv.gz':'65,827 tracts, 204 haplotypes (ITU)','trace_t15000_ocn.csv.gz':'72,462 tracts, 184 haplotypes (Oceania)','trace_t31500_den.csv.gz':'11,567 tracts (super-archaic within Denisovan segments, Oceania)','trace_t31500_nea.csv.gz':'10,890 tracts (link to for_plotting/)'},
  labels='assign_label = NEA, DEN, Ghost, NONE (t31500 tables: NONE/SUPER)',
  branch_times='t1s/t2s = lower/upper end times of introgression branches per segment; unit not stated in archive README (values ~10^3-10^4, consistent with generations)',
  listing='archive_listing.txt'),
 coordinate_handling=lift,
 blockD=BD,
 blockD_bin_membership=J['blockD_exact_bins'],
 trace_sets=dict(definitions={
   'shared_all6_ghost_*':'1 kb bins where every one of the 6 TRACE groups (wAFR/YRI, eAFR/LWK, EUR, EAS, SAS, OCN) has a Ghost-labelled haplotype (any1hap) or >=2/5/10% of its haplotypes; SINGER-excluded bins dropped. Identical to the sets built on 16 Dec in ../overlap/results.',
   'shared_5_excl_OCN_ghost_*':'same but Oceania not required',
   'ghost_in_Afr_and_any_OOA':'wAFR or eAFR has >=1 Ghost haplotype AND at least one of EUR/EAS/SAS/OCN has >=1',
   'ghost_Afr_only_absent_OOA':'wAFR >=1 Ghost haplotype and none in EUR/EAS/SAS/OCN',
   'anylabelafr_*':'same as shared sets but counting Ghost+NEA+DEN labels'},
   bp=J['set_bp'],callable_bp=J['callable_bp'],previous_bed_check=S['prev_bed_comparison'],n_haplotypes=S['n_haplotypes']),
 overlap_by_group=J['groups'],
 subtraction_hypothesis1=sub,
 shift_null=dict(method='circular shift of each TRACE bin track within chromosome, 1000 shifts, seed 20261218',results=J['null']),
 caveats=['TRACE recall is incomplete (preprint ~50%), so a stretch with no TRACE tract is not evidence of absence.',
   'TRACE sometimes labels the same stretch DEN or NEA rather than Ghost (e.g. 6 wAFR haplotypes at block D are labelled DEN), so Ghost-only sets undercount shared archaic tracts.',
   'Overlap is computed on 1 kb bins; catalog stretches are 20-34 kb.',
   'Catalog stretches are Africa-only by construction (outside-Africa frequency ~0 in 1000G), while TRACE assigns labels per haplotype inside its ARG; the two definitions of "shared" differ.'])
json.dump(summary,open('results/trace_overlap_summary.json','w'),indent=1)
# chart
fig,axs=plt.subplots(1,2,figsize=(14,5.6),gridspec_kw=dict(width_ratios=[1.25,1]))
ax=axs[0]
order=['Denisovan-looking','Denisovan-looking_ge34.15','Neanderthal-only','both','neither','ALL203']
labs=['34 Denisovan-\nlooking','12 Denisovan-looking\nat >=34.15','20 Neanderthal-\nonly','15 both','134 neither','all 203']
series=[('shared_all6_ghost_any1hap','Shared ghost, all 6 groups','#c0392b'),('shared_5_excl_OCN_ghost_any1hap','Shared ghost, 5 groups (not Oceania)','#e67e22'),('ghost_in_Afr_and_any_OOA','Ghost in Africa + anywhere outside','#8e44ad'),('ghost_Afr_only_absent_OOA','Ghost in wAFR only (none outside Africa)','#2980b9'),('any_pop_ghost_any','Any ghost tract, any group','#7f8c8d')]
w=0.16
for i,(s,l,c) in enumerate(series):
    vals=[100*J['groups'][g][s]['stretches_any_overlap']/J['groups'][g]['n'] for g in order]
    xs=np.arange(len(order))+(i-2)*w
    ax.bar(xs,vals,w,label=l,color=c)
    for x,v,g in zip(xs,vals,order): ax.text(x,v+1,str(J['groups'][g][s]['stretches_any_overlap']),ha='center',fontsize=7)
ax.set_xticks(range(len(order))); ax.set_xticklabels(labs,fontsize=8)
ax.set_ylabel('% of stretches overlapping (any bp)'); ax.set_ylim(0,100)
ax.legend(fontsize=7,loc='upper left'); ax.set_title('Our catalog vs TRACE tract sets (hg38)',fontsize=10)
ax=axs[1]
P=['wafr','eafr','eur','eas','sas','ocn']; PN=['wAFR\n(YRI)','eAFR\n(LWK)','EUR','EAS','SAS','Oceania']
bd=BD['exact_blockD']['trace']
bottom=np.zeros(len(P))
for lab,c in [('Ghost','#8e44ad'),('DEN','#27ae60'),('NEA','#d35400')]:
    v=np.array([100*bd[k]['labels'].get(lab,{}).get('haps_cov_ge50pct',0)/bd[k]['n_haplotypes'] for k in P])
    ax.bar(PN,v,bottom=bottom,color=c,label=f'TRACE label {lab}')
    for i,x in enumerate(v):
        n=bd[P[i]]['labels'].get(lab,{}).get('haps_cov_ge50pct',0)
        if n: ax.text(i,bottom[i]+x/2,str(n),ha='center',va='center',color='white',fontsize=8)
    bottom+=v
ax.set_ylabel('% of haplotypes with a TRACE tract covering >=50% of block D')
ax.set_title('chr10 block D (hg38 64,664,651-64,698,911) in TRACE',fontsize=10)
ax.legend(fontsize=8)
fig.suptitle('TRACE Zenodo archive vs our catalog - untested hypothesis check',fontsize=11)
fig.tight_layout(); fig.savefig('results/trace_overlap.png',dpi=140)
print('ok')
