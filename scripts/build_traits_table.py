#!/usr/bin/env python3
"""GD-76: build traits_functional_34.tsv (one row per Denisovan-looking stretch) from Part A outputs. UNTESTED HYPOTHESIS WORK."""
import csv, json, math
from collections import defaultdict, Counter
O='/workspace/ghost-dna/catalog/traits_and_two_waves/'
ref=list(csv.DictReader(open(O+'../superarchaic_overlap/superarchaic_inversions_genes_34.tsv'),delimiter='\t'))
order=sorted(ref,key=lambda k:(int(k['chrom'][3:]),int(k['hg19_start'])))
ann=list(csv.DictReader(open(O+'diagnostic_deep_snps_34_annotated.tsv'),delimiter='\t'))
gw=list(csv.DictReader(open(O+'gwas_ld_check_34.tsv'),delimiter='\t'))
qt=list(csv.DictReader(open(O+'gtex_diagnostic_snp_qtls.tsv'),delimiter='\t'))
def f(x):
    try:
        v=float(x); return None if math.isnan(v) else v
    except: return None
out=[]
for i,s in enumerate(order):
    nm=s['id']; rr=[r for r in ann if r['id']==nm]
    def hits(keys, asm):
        res=[]
        for r in rr:
            t=r['vep%s_coding_utr_splice'%asm]
            if any(k in t for k in keys): res.append(r)
        return res
    mis37=hits(['missense'],'37'); mis38=hits(['missense'],'38')
    def desc(rs, asm):
        o=[]
        for r in rs:
            t=r['vep%s_coding_utr_splice'%asm]
            parts=[p for p in t.split(' ; ') if 'missense' in p]
            canon=[p for p in parts if '[canonical]' in p]
            o.append('%s %s (deep allele %s, %s; Altai Denisovan: %s) %s'%(r['rsid'], (canon or parts)[0].replace(' [canonical]',''), r['deep_allele'],
                     'derived' if r['deep_allele_is_derived']=='True' else 'ancestral', r['denisovan_state'], '' if canon else '[non-canonical transcript only]'))
        return ' | '.join(o)
    utr=hits(['5_prime_UTR','3_prime_UTR'],'38'); spl=hits(['splice'],'38'); syn=hits(['synonymous'],'38')
    g=[r for r in gw if r['id']==nm]
    gok=[r for r in g if r['status']=='ok']
    best=max(gok,key=lambda r:max(f(r['r2_deep_cluster_allAFR']) or 0, f(r['r2_deep_vs_ordinary_only']) or 0)) if gok else None
    tag=[r for r in gok if (f(r['r2_deep_cluster_allAFR']) or 0)>=0.5 or (f(r['r2_deep_vs_ordinary_only']) or 0)>=0.5]
    mod=[r for r in gok if 0.2<=max(f(r['r2_deep_cluster_allAFR']) or 0, f(r['r2_deep_vs_ordinary_only']) or 0)<0.5]
    q=[r for r in qt if r['id']==nm]
    qe=[r for r in q if r['qtl_type']=='eQTL']; qs=[r for r in q if r['qtl_type']=='sQTL']
    def qsum(qs_):
        if not qs_: return '', '', ''
        b=min(qs_,key=lambda r:float(r['best_p']))
        genes=sorted(set(r['gene'] for r in qs_))
        return ('%s %s in %s: NES for deep allele %s (%s), p=%.1e'%(b['rsid'],b['gene'],b['best_tissue'],b['nes_for_deep_allele_best'],b['direction_deep_allele'],float(b['best_p'])),
                len(set(r['rsid'] for r in qs_)), '|'.join(genes))
    be, ne, ge = qsum(qe); bs, ns, gs = qsum(qs)
    out.append(dict(n=i+1, id=nm, chrom=s['chrom'], hg19_start=s['hg19_start'], hg19_end=s['hg19_end'], hg38_start=s['hg38_start'], hg38_end=s['hg38_end'],
        gene_class=s['gene_class'], genes_overlapping=s['genes_overlapping'] or 'intergenic', papuan_shared=s['papuan_shared'],
        n_diagnostic_deep_snps=len(rr), n_diagnostic_with_rsid=sum(r['rsid'].startswith('rs') for r in rr),
        n_diagnostic_denisovan_carries_deep_allele=sum(r['denisovan_state']=='deep' for r in rr),
        missense_grch37=desc(mis37,'37'), missense_grch38=desc(mis38,'38'),
        n_utr_diagnostic_snps_grch38=len(utr), utr_genes='|'.join(sorted(set(p.split(':')[0] for r in utr for p in r['vep38_coding_utr_splice'].split(' ; ') if 'UTR' in p))),
        n_splice_region_diagnostic_snps_grch38=len(spl), n_synonymous_diagnostic_snps_grch38=len(syn),
        gwas_sig_snps_within_100kb=len(g), gwas_snps_with_ld_computed=len(gok),
        gwas_best_snp=best['gwas_snp'] if best else '', gwas_best_trait=best['traits'][:150] if best else '',
        gwas_best_r2_deep_cluster_allAFR=best['r2_deep_cluster_allAFR'] if best else '', gwas_best_r2_deep_vs_ordinary=best['r2_deep_vs_ordinary_only'] if best else '',
        gwas_tagged_r2_ge_0p5=' | '.join('%s %s (r2 allAFR %s, deep-vs-ord %s, p=%s, %s)'%(r['gwas_snp'],r['traits'][:60],r['r2_deep_cluster_allAFR'],r['r2_deep_vs_ordinary_only'],r['best_p'],'diagnostic SNP' if r['is_diagnostic_deep_snp']=='True' else 'proxy') for r in tag),
        gwas_moderate_r2_0p2_to_0p5=' | '.join('%s %s (r2 allAFR %s, deep-vs-ord %s)'%(r['gwas_snp'],r['traits'][:50],r['r2_deep_cluster_allAFR'],r['r2_deep_vs_ordinary_only']) for r in mod),
        gtex_eqtl_diagnostic_snps=ne if qe else 0, gtex_eqtl_genes=ge, gtex_best_eqtl=be,
        gtex_sqtl_diagnostic_snps=ns if qs else 0, gtex_sqtl_genes=gs, gtex_best_sqtl=bs))
out_path=O+'traits_functional_34.tsv'
with open(out_path,'w') as fh:
    w=csv.DictWriter(fh,fieldnames=list(out[0]),delimiter='\t'); w.writeheader(); w.writerows(out)
for r in out:
    print(r['n'], r['id'][16:], r['genes_overlapping'], 'diag',r['n_diagnostic_deep_snps'], '| mis37:',r['missense_grch37'][:120],'| mis38:',r['missense_grch38'][:200])
    print('     GWAS best', r['gwas_best_snp'], r['gwas_best_r2_deep_cluster_allAFR'], r['gwas_best_r2_deep_vs_ordinary'], '| tagged:', r['gwas_tagged_r2_ge_0p5'][:250])
    print('     eQTL:', r['gtex_eqtl_diagnostic_snps'], r['gtex_best_eqtl'], '| sQTL:', r['gtex_sqtl_diagnostic_snps'], r['gtex_best_sqtl'])
