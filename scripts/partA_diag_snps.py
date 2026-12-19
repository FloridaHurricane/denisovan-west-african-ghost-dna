#!/usr/bin/env python3
"""GD-76 Part A step 1: diagnostic deep-copy SNPs for all 34 Denisovan-looking stretches (local core tables built from
gnomAD HGDP+1kGP haplotypes; deep 'blk' vs ordinary 'ord' African groups as in the ape check). UNTESTED HYPOTHESIS WORK."""
import numpy as np, csv, glob, os, json
G='/workspace/ghost-dna/catalog/'; O=G+'traits_and_two_waves/'
ref34={r['id']:r for r in csv.DictReader(open(G+'superarchaic_overlap/superarchaic_inversions_genes_34.tsv'),delimiter='\t')}
rows=[]
for f in sorted(glob.glob(G+'denisovan_origin/scratch/step34/core_*.npz')):
    nm=os.path.basename(f)[5:-4]; c=np.load(f)
    d=c['diag']
    for i in np.where(d)[0]:
        ref=chr(c['ref'][i]); alt=chr(c['alt'][i]); blk=chr(c['blk_al'][i]); orda=chr(c['ord_al'][i]); anc=chr(c['anc'][i])
        # deep-copy allele frequency: pb/po are ALT frequencies
        fb = c['pb'][i] if blk==alt else 1-c['pb'][i]
        fo = c['po'][i] if blk==alt else 1-c['po'][i]
        den=[int(x) for x in c['den'][i]]
        dd=[chr(x) for x in den if x>0]
        if not dd: dstate='uncalled'
        elif blk in dd and orda not in dd: dstate='deep'
        elif orda in dd and blk not in dd: dstate='ordinary'
        elif blk in dd and orda in dd: dstate='het'
        else: dstate='other'
        rows.append(dict(id=nm, chrom='chr'+str(c['ch']), hg19_pos=int(c['pos19'][i]), hg38_pos=int(c['pos'][i]), ref=ref, alt=alt,
            deep_allele=blk, ordinary_allele=orda, ancestral_allele=anc, deep_allele_is_derived=(blk!=anc),
            freq_deep_allele_in_deep_group=round(float(fb),3), freq_deep_allele_in_ordinary_group=round(float(fo),3),
            delta_af=round(float(fb-fo),3), denisovan_alleles=''.join(dd) or '.', denisovan_state=dstate,
            genes_overlapping=ref34[nm]['genes_overlapping']))
with open(O+'diagnostic_deep_snps_34.tsv','w') as fh:
    w=csv.DictWriter(fh,fieldnames=list(rows[0]),delimiter='\t'); w.writeheader(); w.writerows(rows)
from collections import Counter
print(len(rows), Counter(r['denisovan_state'] for r in rows), 'derived', sum(r['deep_allele_is_derived'] for r in rows))
print('hg19 missing', sum(r['hg19_pos']<=0 for r in rows))
