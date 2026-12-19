#!/usr/bin/env python3
"""GD-76 Part A step 3: GWAS Catalog (release 2026-12-08, GRCh38 positions) genome-wide-significant (p<5e-8) associations within
100 kb of each of the 34 stretches, and linkage (r^2) in African haplotypes (gnomAD HGDP+1kGP, local) between each GWAS SNP and
the deep-copy cluster (1 = deep 'blk' haplotype, 0 = other African haplotype). UNTESTED HYPOTHESIS WORK."""
import csv, pickle, numpy as np, os, json
from collections import defaultdict
csv.field_size_limit(10**9)
G='/workspace/ghost-dna/catalog/'; O=G+'traits_and_two_waves/'
ref={r['id']:r for r in csv.DictReader(open(G+'superarchaic_overlap/superarchaic_inversions_genes_34.tsv'),delimiter='\t')}
ann=list(csv.DictReader(open(O+'diagnostic_deep_snps_34_annotated.tsv'),delimiter='\t'))
diag_rs={r['rsid']:r for r in ann}
F=100000
assoc=defaultdict(list)
with open(O+'scratch/gwas-catalog-download-associations-v1.0-full.tsv',encoding='utf-8',errors='replace') as fh:
    for r in csv.DictReader(fh,delimiter='\t'):
        ch=r['CHR_ID']; pos=r['CHR_POS']
        if not pos.isdigit() or not ch.isdigit(): continue
        try: p=float(r['P-VALUE'])
        except: continue
        if p>=5e-8: continue
        pos=int(pos)
        for nm,s in ref.items():
            if s['chrom']=='chr'+ch and int(s['hg38_start'])-F<=pos<=int(s['hg38_end'])+F:
                assoc[nm].append(dict(pos=pos,p=p,trait=r['DISEASE/TRAIT'],snp=r['SNPS'].strip(),risk=r['STRONGEST SNP-RISK ALLELE'],
                                      gene=r['MAPPED_GENE'],pmid=r['PUBMEDID'],author=r['FIRST AUTHOR'],year=r['DATE'][:4],ctx=r['CONTEXT']))
lab=json.load(open(G+'denisovan_origin/scratch/step34/sample_labels.json'))
is1kg=np.array([lab[i//2][0]=='1KG' for i in range(8182)])
def r2(x,y):
    if x.std()==0 or y.std()==0: return float('nan')
    return float(np.corrcoef(x,y)[0,1]**2)
out=[]
for nm,s in ref.items():
    w=np.load(G+'denisovan_origin/windows/%s.npz'%nm); c=np.load(G+'denisovan_origin/scratch/step34/core_%s.npz'%nm)
    pos=w['pos']; H=None
    afr=c['afr_h']; blk=c['blk_full']; ordf=c['ord_full']
    afr1=afr&is1kg
    L=assoc.get(nm,[])
    bysnp=defaultdict(list)
    for a in L: bysnp[(a['snp'],a['pos'])].append(a)
    for (snp,p),aa in bysnp.items():
        rec=dict(id=nm, chrom=s['chrom'], stretch_hg38='%s-%s'%(s['hg38_start'],s['hg38_end']), gwas_snp=snp, gwas_pos_hg38=p,
                 inside_stretch=int(s['hg38_start'])<=p<=int(s['hg38_end']), n_assoc=len(aa),
                 best_p=min(a['p'] for a in aa), traits=' | '.join(sorted(set(a['trait'] for a in aa)))[:400],
                 risk_alleles=' | '.join(sorted(set(a['risk'] for a in aa)))[:200], mapped_genes=' | '.join(sorted(set(a['gene'] for a in aa)))[:120],
                 is_diagnostic_deep_snp=snp in diag_rs and diag_rs[snp]['id']==nm)
        simple = snp.startswith('rs') and all(ch.isdigit() for ch in snp[2:])
        idx=np.where(pos==p)[0]
        if not simple:
            rec.update(status='multi-SNP/haplotype or non-rs entry; LD not computed')
        elif len(idx)==0:
            rec.update(status='GWAS SNP not a variant site in local African haplotype data (monomorphic/absent); LD not computed')
        else:
            if H is None: H=np.unpackbits(w['H'],axis=1)[:,:8182]
            i=idx[0]; g=H[i].astype(float)
            altf_blk=g[blk].mean(); altf_ord=g[ordf].mean()
            rec.update(status='ok', local_ref=str(w['ref'][i]), local_alt=str(w['alt'][i]),
                alt_freq_deep_group=round(float(altf_blk),3), alt_freq_ordinary_group=round(float(altf_ord),3),
                r2_deep_cluster_allAFR=round(r2(g[afr],blk[afr].astype(float)),3),
                r2_deep_cluster_1kGAFR=round(r2(g[afr1],blk[afr1].astype(float)),3),
                r2_deep_vs_ordinary_only=round(r2(g[blk|ordf],blk[blk|ordf].astype(float)),3))
            # best LD with any diagnostic deep SNP
            dp=[int(x['hg38_pos']) for x in ann if x['id']==nm]
            di=np.where(np.isin(pos,dp))[0]
            best=0.0; bestpos=None
            for j in di:
                v=r2(g[afr],H[j,afr].astype(float))
                if v==v and v>best: best=v; bestpos=int(pos[j])
            rec.update(max_r2_with_diagnostic_snp_allAFR=round(best,3), best_diagnostic_snp_hg38=bestpos)
        out.append(rec)
keys=[]
for r in out:
    for k in r:
        if k not in keys: keys.append(k)
out.sort(key=lambda r:(r['id'], -(r.get('r2_deep_cluster_allAFR') or 0) if isinstance(r.get('r2_deep_cluster_allAFR'),float) else 0))
with open(O+'gwas_ld_check_34.tsv','w') as fh:
    wr=csv.DictWriter(fh,fieldnames=keys,delimiter='\t'); wr.writeheader(); wr.writerows(out)
print(len(out), 'GWAS SNP entries;', sum(r.get('status')=='ok' for r in out),'with LD')
ok=[r for r in out if r.get('status')=='ok']
for r in sorted(ok,key=lambda r:-r['r2_deep_cluster_allAFR'])[:40]:
    print(r['id'][16:], r['gwas_snp'], r['gwas_pos_hg38'], 'in' if r['inside_stretch'] else 'flank', '%.1e'%r['best_p'], 'r2=',r['r2_deep_cluster_allAFR'], r['r2_deep_cluster_1kGAFR'], 'maxdiag=',r['max_r2_with_diagnostic_snp_allAFR'], 'diag' if r['is_diagnostic_deep_snp'] else '', '|', r['traits'][:90])
from collections import Counter
print(Counter(r['status'] for r in out))
