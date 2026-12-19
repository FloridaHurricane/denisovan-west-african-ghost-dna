import csv, json
G='/workspace/ghost-dna/catalog/'
rows=list(csv.DictReader(open(G+'results/catalog_full.tsv'),delimiter='\t'))
t1={json.loads(l)['id']:json.loads(l) for l in open(G+'results/tier1_eval.jsonl')}
t2={json.loads(l)['id']:json.loads(l) for l in open(G+'followup/results/check3_neither_tier2.jsonl')}
b=[json.loads(l) for l in open(G+'followup/results/check3b_neither_freq.jsonl')]
out=[]
for r in rows:
    if r['verdict'] in ('Verified-Denisovan-derived','Verified-Neanderthal-derived','Verified-Both-archaic'):
        cat={'Verified-Denisovan-derived':'Denisovan-looking','Verified-Neanderthal-derived':'Neanderthal-only','Verified-Both-archaic':'both'}[r['verdict']]
        out.append(dict(id=r['id'],cat=cat,ch=r['ch'],pos0=int(r['pos0']),pos1=int(r['pos1']),b38=int(r['b38']),e38=int(r['e38']),d_blk_ord=float(r['d_blk_ord']),f_blk_afr=float(r['f_blk_afr'])))
byid={r['id']:r for r in rows}
for x in b:
    if x['id'] in byid:
        r=byid[x['id']]; pos1=int(r['pos1']); d=float(r['d_blk_ord'])
    else:
        pos1=int(t1[x['id']]['pos1']); d=float(t2[x['id']]['d_blk_ord']) if x['id'] in t2 else None
    out.append(dict(id=x['id'],cat='neither',ch=str(x['ch']),pos0=int(x['pos0']),pos1=pos1,b38=int(x['b38']),e38=int(x['e38']),d_blk_ord=d,f_blk_afr=(float(x['f_blk_afr']) if x.get('f_blk_afr') is not None else None)))
import collections
print(len(out), collections.Counter(o['cat'] for o in out), 'dup ids', len(out)-len(set(o['id'] for o in out)))
print('neither missing d', sum(1 for o in out if o['d_blk_ord'] is None))
with open('catalog203.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0].keys()),delimiter='\t'); w.writeheader(); [w.writerow(o) for o in out]
