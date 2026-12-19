#!/usr/bin/env python3
"""GD-63 Test #3: stream the 34-kb CORE windows of the 34 Denisovan-looking African stretches from three high-coverage
Neanderthal all-sites VCFs (hg19, MPI-EVA): Vindija 33.19, Altai Neanderthal, Chagyrskaya 8. Single-threaded. UNTESTED HYPOTHESIS WORK."""
import sys, os, csv, json, gzip, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY")
import ylib as Y
O = "/workspace/ghost-dna/catalog/denisovan_origin/"; SC = O + "scratch/step34/"; os.makedirs(SC, exist_ok=True)
Y.L.LOG = O + "bytes_step3_step4.log"; Y.L.LIMIT = 450e6
URL = {"vin": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chr%s_mq25_mapab100.vcf.gz",
       "altnea": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz",
       }
def tbi(tag, ch):
    fn = SC + "%s%s.tbi" % (tag, ch)
    if not os.path.exists(fn): open(fn, "wb").write(gzip.decompress(Y.L.http(URL[tag] % ch + ".tbi", tag="index_%s%s" % (tag, ch))))
    return Y.L.parse_tbi(open(fn, "rb").read())
B2 = {"A": 65, "C": 67, "G": 71, "T": 84}
rows = [r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
for r in rows:
    nm, ch, b, e = r["id"], r["ch"], int(r["b38"]), int(r["e38"])
    out = SC + "nea_%s.npz" % nm
    if os.path.exists(out): continue
    w = np.load(O + "windows/%s.npz" % nm)
    p19 = w["pos19"]; m = (w["pos"] >= b) & (w["pos"] <= e) & (p19 > 0)
    s19, e19 = int(p19[m].min()), int(p19[m].max())
    res = {}
    u0 = Y.L.used()
    for tag in ("vin", "altnea"):
        dpos = []; dgt = []; dgq = []
        for p, f in Y.stream(URL[tag], tbi(tag, ch), ch, s19 - 2, e19 + 2, "%s_core_%s" % (tag, nm)):
            d = dict(zip(f[8].split(b":"), f[9].split(b":")))
            gt = d.get(b"GT", b".").decode()
            if "." in gt: continue
            refb = f[3].decode()
            if len(refb) != 1 or refb not in B2: continue
            als = [refb] + [x for x in f[4].decode().split(",") if x != "."]
            try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
            except Exception: continue
            if len(gg) != 2 or any(len(x) != 1 or x not in B2 for x in gg): continue
            try: q = float(d.get(b"GQ", b"-1"))
            except Exception: q = -1
            dpos.append(p); dgt.append((B2[gg[0]], B2[gg[1]])); dgq.append(q)
        res[tag + "_pos19"] = np.array(dpos, np.int64); res[tag + "_gt"] = np.array(dgt, np.uint8).reshape(-1, 2); res[tag + "_gq"] = np.array(dgq, np.float32)
    np.savez_compressed(out, s19=s19, e19=e19, **res)
    print(nm, {t: len(res[t + "_pos19"]) for t in URL}, "span19", e19 - s19, "; bytes %.2f MB, total %.2f MB" % ((Y.L.used() - u0) / 1e6, Y.L.used() / 1e6), flush=True)
