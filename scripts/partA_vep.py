#!/usr/bin/env python3
"""GD-76 Part A step 2: Ensembl VEP (GRCh37 REST) annotation + rsIDs for diagnostic deep-copy SNPs; GRCh38 VEP cross-check of
alleles/consequences. Tracks downloaded bytes. UNTESTED HYPOTHESIS WORK."""
import csv, json, time, urllib.request, os
O='/workspace/ghost-dna/catalog/traits_and_two_waves/'
rows=list(csv.DictReader(open(O+'diagnostic_deep_snps_34.tsv'),delimiter='\t'))
BYT=0
def post(host, variants, extra):
    global BYT
    url='https://%s/vep/human/region?%s'%(host,extra)
    req=urllib.request.Request(url,data=json.dumps({'variants':variants}).encode(),headers={'Content-Type':'application/json','Accept':'application/json'})
    for t in range(4):
        try:
            with urllib.request.urlopen(req,timeout=120) as r:
                b=r.read(); BYT+=len(b); return json.loads(b)
        except Exception as e:
            print('retry',t,e,flush=True); time.sleep(3+5*t)
    raise RuntimeError('VEP failed')
extra='canonical=1&numbers=1&sift=b&polyphen=b&hgvs=1&variant_class=1'
out37=[]; out38=[]
for i in range(0,len(rows),200):
    ch=rows[i:i+200]
    v37=['%s %d %d %s/%s 1'%(r['chrom'][3:],int(r['hg19_pos']),int(r['hg19_pos']),r['ref'],r['alt']) for r in ch]
    v38=['%s %d %d %s/%s 1'%(r['chrom'][3:],int(r['hg38_pos']),int(r['hg38_pos']),r['ref'],r['alt']) for r in ch]
    out37+=post('grch37.rest.ensembl.org',v37,extra); time.sleep(0.5)
    out38+=post('rest.ensembl.org',v38,extra); time.sleep(0.5)
    print(i,len(out37),len(out38),BYT,flush=True)
json.dump(dict(grch37=out37,grch38=out38),open(O+'vep_diagnostic_snps.json','w'))
open(O+'bytes_downloaded.log','a').write('partA_vep.py ensembl VEP GRCh37+GRCh38 POST responses: %d bytes\n'%BYT)
print('bytes',BYT)
