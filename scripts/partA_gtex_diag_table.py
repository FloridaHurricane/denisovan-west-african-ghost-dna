#!/usr/bin/env python3
"""GD-76 Part A: table of GTEx v8 significant eQTLs/sQTLs at diagnostic deep-copy SNPs, with effect direction oriented to the
deep-copy allele (GTEx NES is per ALT allele). UNTESTED HYPOTHESIS WORK."""
import csv, json
from collections import defaultdict
O='/workspace/ghost-dna/catalog/traits_and_two_waves/'
ann=list(csv.DictReader(open(O+'diagnostic_deep_snps_34_annotated.tsv'),delimiter='\t'))
pos={(r['chrom'],int(r['hg38_pos'])):r for r in ann}
ref=list(csv.DictReader(open(O+'../superarchaic_overlap/superarchaic_inversions_genes_34.tsv'),delimiter='\t'))
order=sorted(ref,key=lambda k:(int(k['chrom'][3:]),int(k['hg19_start'])))
num={k['id']:i+1 for i,k in enumerate(order)}
d=json.load(open(O+'scratch/gtex/diagnostic_variant_qtls.json'))
out=[]
for ep,typ in (('singleTissueEqtl','eQTL'),('singleTissueSqtl','sQTL')):
    g=defaultdict(list)
    for x in d[ep]:
        a=pos[(x['chromosome'],x['pos'])]
        parts=x['variantId'].split('_'); galt=parts[3]
        sign=1 if galt==a['deep_allele'] else (-1 if galt==a['ordinary_allele'] else 0)
        g[(a['id'],a['rsid'],x['geneSymbol'],x.get('phenotypeId',''))].append((x,sign,galt))
    for (nm,rs,gene,phen),xs in g.items():
        best=min(xs,key=lambda t:t[0]['pValue'])
        a=[r for r in ann if r['id']==nm and r['rsid']==rs][0]
        nes_deep=[t[0]['nes']*t[1] for t in xs]
        out.append(dict(n=num[nm], id=nm, qtl_type=typ, rsid=rs, hg19_pos=a['hg19_pos'], hg38_pos=a['hg38_pos'], deep_allele=a['deep_allele'],
            ordinary_allele=a['ordinary_allele'], denisovan_state=a['denisovan_state'], gene=gene, phenotype=phen if typ=='sQTL' else '',
            n_tissues=len(set(t[0]['tissueSiteDetailId'] for t in xs)),
            tissues='|'.join(sorted(set(t[0]['tissueSiteDetailId'] for t in xs))),
            best_tissue=best[0]['tissueSiteDetailId'], best_p=best[0]['pValue'],
            nes_for_deep_allele_best=round(best[0]['nes']*best[1],3),
            direction_deep_allele=('higher' if best[0]['nes']*best[1]>0 else 'lower') if best[1]!=0 else 'allele orientation unclear',
            n_tissues_deep_higher=sum(v>0 for v in nes_deep), n_tissues_deep_lower=sum(v<0 for v in nes_deep)))
out.sort(key=lambda r:(r['n'],r['qtl_type'],r['best_p']))
with open(O+'gtex_diagnostic_snp_qtls.tsv','w') as fh:
    w=csv.DictWriter(fh,fieldnames=list(out[0]),delimiter='\t'); w.writeheader(); w.writerows(out)
for r in out:
    print(r['n'], r['id'][16:], r['qtl_type'], r['rsid'], 'den='+r['denisovan_state'], r['gene'], 'tissues',r['n_tissues'], 'best',r['best_tissue'], 'p %.1e'%r['best_p'], 'NES_deep',r['nes_for_deep_allele_best'], r['direction_deep_allele'], '+%d/-%d'%(r['n_tissues_deep_higher'],r['n_tissues_deep_lower']), r['tissues'][:150])
