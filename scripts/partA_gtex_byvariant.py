#!/usr/bin/env python3
"""GD-76 Part A step 4b: GTEx v8 significant single-tissue eQTLs and sQTLs for the diagnostic deep-copy SNPs themselves
(query by GTEx variant ID, both REF/ALT orders), all 34 stretches. UNTESTED HYPOTHESIS WORK."""
import csv, json, time, urllib.request, urllib.parse
O='/workspace/ghost-dna/catalog/traits_and_two_waves/'
ann=list(csv.DictReader(open(O+'diagnostic_deep_snps_34_annotated.tsv'),delimiter='\t'))
vids=[]
for r in ann:
    ch=r['chrom']; p=r['hg38_pos']
    vids += ['%s_%s_%s_%s_b38'%(ch,p,r['ref'],r['alt']),'%s_%s_%s_%s_b38'%(ch,p,r['alt'],r['ref'])]
BYT=0; out={}
for ep in ('singleTissueEqtl','singleTissueSqtl'):
    res=[]
    for i in range(0,len(vids),300):
        q=[('datasetId','gtex_v8'),('itemsPerPage','5000')]+[('variantId',v) for v in vids[i:i+300]]
        u='https://gtexportal.org/api/v2/association/%s?'%ep+urllib.parse.urlencode(q)
        for t in range(4):
            try:
                b=urllib.request.urlopen(u,timeout=180).read(); BYT+=len(b); d=json.loads(b); break
            except Exception as e:
                print('retry',e); time.sleep(5)
        res+=d['data']
        pages=d['paging_info']['numberOfPages']
        for pg in range(1,pages):
            b=urllib.request.urlopen(u+'&page=%d'%pg,timeout=180).read(); BYT+=len(b); res+=json.loads(b)['data']
        print(ep,i,len(res),BYT,flush=True); time.sleep(0.3)
    out[ep]=res
json.dump(out,open(O+'scratch/gtex/diagnostic_variant_qtls.json','w'))
open(O+'bytes_downloaded.log','a').write('partA_gtex_byvariant.py GTEx API responses: %d bytes\n'%BYT)
print('bytes',BYT, {k:len(v) for k,v in out.items()})
