import sys, json, time; sys.path.insert(0,'/workspace/ghost-dna/followup/stageY')
import ylib as Yl
k, n = int(sys.argv[1]), int(sys.argv[2]); loci = json.load(open(Yl.Y + 'results/loci_fetch.json'))
for i, l in enumerate(loci):
    if i % n != k: continue
    t = time.time(); u0 = Yl.L.used()
    try: res = Yl.fetch_locus(l["name"], l["ch"], l["b38"], l["e38"], archaic=False)
    except Exception as e: res = ('ERR', repr(e)[:300])
    print(l['name'], res[1] if res[0] != 'ERR' else res, 'bytes %.2f MB' % ((Yl.L.used() - u0) / 1e6), '%.0fs' % (time.time() - t), 'total %.1f MB' % (Yl.L.used() / 1e6), flush=True)
