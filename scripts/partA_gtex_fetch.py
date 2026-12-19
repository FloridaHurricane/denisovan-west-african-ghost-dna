#!/usr/bin/env python3
"""GD-76 Part A step 4: fetch GTEx v8 significant single-tissue eQTLs (GTEx Portal API v2, by location, all 54 tissues) for each
stretch +/- 100 kb, and significant sQTLs for genes overlapping each stretch. Caches responses. UNTESTED HYPOTHESIS WORK."""
import csv, json, time, urllib.request, urllib.parse, os
G='/workspace/ghost-dna/catalog/'; O=G+'traits_and_two_waves/'; C=O+'scratch/gtex/'
os.makedirs(C,exist_ok=True)
ref=list(csv.DictReader(open(G+'superarchaic_overlap/superarchaic_inversions_genes_34.tsv'),delimiter='\t'))
BYT=0
def get(url):
    global BYT
    for t in range(5):
        try:
            with urllib.request.urlopen(url,timeout=120) as r:
                b=r.read(); BYT+=len(b); return json.loads(b)
        except Exception as e:
            print('retry',t,url,e,flush=True); time.sleep(3+5*t)
    raise RuntimeError('fail '+url)
tissues=[x['tissueSiteDetailId'] for x in get('https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v8&itemsPerPage=100')['data']]
F=100000
for s in ref:
    nm=s['id']; ch=s['chrom']; a=int(s['hg38_start'])-F; b=int(s['hg38_end'])+F
    fn=C+'eqtl_%s.json'%nm
    if os.path.exists(fn): continue
    res=[]
    for t in tissues:
        d=get('https://gtexportal.org/api/v2/association/singleTissueEqtlByLocation?'+urllib.parse.urlencode(dict(tissueSiteDetailId=t,chromosome=ch,start=a,end=b,datasetId='gtex_v8')))
        res+=d.get('singleTissueEqtl',[])
        time.sleep(0.05)
    json.dump(res,open(fn,'w'))
    print(nm[16:],'eqtl rows',len(res),BYT,flush=True)
# genes overlapping: use GTEx gene reference by symbol
for s in ref:
    nm=s['id']
    genes=[g for g in s['genes_overlapping'].split(';') if g]
    fn=C+'sqtl_%s.json'%nm
    if os.path.exists(fn) or not genes: continue
    out={}
    for g in genes:
        gd=get('https://gtexportal.org/api/v2/reference/gene?'+urllib.parse.urlencode(dict(geneId=g,datasetId='gtex_v8')))
        ids=[x['gencodeId'] for x in gd.get('data',[]) if x.get('geneSymbolUpper')==g.upper()]
        rows=[]
        for gid in ids[:1]:
            page=0
            while True:
                d=get('https://gtexportal.org/api/v2/association/singleTissueSqtl?'+urllib.parse.urlencode(dict(gencodeId=gid,datasetId='gtex_v8',itemsPerPage=1000,page=page)))
                rows+=d.get('data',[])
                if page+1>=d['paging_info']['numberOfPages']: break
                page+=1
        out[g]=dict(gencode=ids[:1],rows=rows)
    json.dump(out,open(fn,'w'))
    print(nm[16:],'sqtl',{g:len(v['rows']) for g,v in out.items()},BYT,flush=True)
open(O+'bytes_downloaded.log','a').write('partA_gtex_fetch.py GTEx API responses: %d bytes\n'%BYT)
print('bytes',BYT)
