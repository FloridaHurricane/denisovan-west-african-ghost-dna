# Stage Y2 part 2a: 40 random autosomal 40-kb windows (hg38), haplotype slices from the gnomAD HGDP+1KG phased BCFs. Untested-hypothesis work.
import sys, os, json, gzip, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import ylib2 as Z
Yl = Z.Yl; L = Z.L; BR = Yl.BR
os.makedirs(Z.SC + "reg", exist_ok=True)
# hg38 chromosome sizes from the chain header
size = {}
for l in gzip.open(Z.SC + "chain.gz", "rt"):
    if l.startswith("chain"):
        t = l.split(); size[t[7]] = int(t[8])
auto = ["chr%d" % i for i in range(1, 23)]; tot = sum(size[c] for c in auto)
drv = [(l["ch"], l["b38"], l["e38"]) for l in Z.LOCI.values()] + [("10", 64630000, 64730000)]
rng = np.random.default_rng(20261217); WIN = 40000
def candidate():
    x = int(rng.integers(0, tot))
    for c in auto:
        if x < size[c]: return c[3:], x
        x -= size[c]
cands = []
while len(cands) < 140:
    ch, b = candidate(); e = b + WIN
    if b < 3_000_000 or e > size["chr" + ch] - 3_000_000: continue             # stay off telomeres
    if any(ch == c and b < e2 + 1_000_000 and e > b2 - 1_000_000 for c, b2, e2 in drv): continue
    if any(ch == c and abs(b - b2) < WIN for c, b2 in [(x[0], x[1]) for x in cands]): continue
    cands.append((ch, b, e))
# screens (index-only): single chain block over the whole window (alignable to hg19 for the archaic VCFs) and BCF chunk size within the driver range
def bcf_bytes(ch, b, e):
    ix = Yl.csi(ch); h, rid = Yl.hdr(ch); return sum(((bb >> 16) - (a >> 16)) + 70000 for a, bb in BR.chunks(ix, rid, b, e))
drv_est = [bcf_bytes(c, b, e) for c, b, e in drv if c != "1"][:0]
chosen = []; log = []
for ch, b, e in cands:
    if len(chosen) >= 40: break
    try:
        s19, e19, bb = Yl.hg19_span(ch, b, e)
    except Exception as ex:
        log.append((ch, b, "nolift")); continue
    if len(bb) != 1 or abs((e19 - s19) - WIN) > 200: log.append((ch, b, "chain-not-single-block")); continue
    est = bcf_bytes(ch, b, e)
    if est < 250_000 or est > 2_200_000: log.append((ch, b, "bcf-bytes %d out of range" % est)); continue
    chosen.append(dict(name="rnd_chr%s_%d" % (ch, b), ch=ch, b38=b, e38=e, est=est))
print("chosen", len(chosen), "screened out", len(log), "index bytes used so far %.1f MB" % Z.used_mb(), "est data MB %.1f" % (sum(c["est"] for c in chosen) / 1e6)); print(log[:12])
json.dump(dict(chosen=chosen, screened_out=log), open(Z.Y2 + "results/baseline_windows.json", "w"))
for c in chosen:
    u0 = Z.used_mb()
    try: res = Yl.fetch_locus(c["name"], c["ch"], c["b38"], c["e38"], archaic=False)
    except Exception as ex: res = ("ERR", repr(ex)[:200])
    print(c["name"], res[1] if res[0] != "ERR" else res, "%.2f MB" % (Z.used_mb() - u0), "total %.1f" % Z.used_mb(), flush=True)
    if Z.used_mb() > 110: print("stop: phase budget"); break
