# Stage K byte estimate (UNTESTED-HYPOTHESIS WORK): Denisova (Pruefer 2017 snpAD re-call of the Meyer 2012 Altai Denisovan) index-based size estimate.
import sys, os, gzip, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
K = "/workspace/ghost-dna/followup/stageK/"; SC = K + "scratch/"; L.LOG = K + "bytes_K.log"; L.LIMIT = 2.0e9
DEN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
def idx(tag, U, ch):
    t = SC + "idx/%s%s.tbi" % (tag, ch)
    if not os.path.exists(t): open(t, "wb").write(gzip.decompress(L.http(U % ch + ".tbi", tag="index_%s%s" % (tag, ch))))
    return L.parse_tbi(open(t, "rb").read())
B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz")
pc = {}
for p, c, s, k in zip(B["piece"], B["chrom"], B["bin_start"], B["cls"]):
    x = pc.setdefault(int(p), [str(c), int(s), int(s) + 1000, str(k)]); x[1] = min(x[1], int(s)); x[2] = max(x[2], int(s) + 1000)
d = json.load(open("/workspace/ghost-dna/followup/stageI/results/stageI_real_windows.json")); W = d["windows"]; pig = d["pi_genome"]
dep = np.array([w["dxy"] / pig for w in W]); q50 = np.percentile(dep[[w["cls"] == "X" for w in W]], 50)
keep = [w for w, x in zip(W, dep) if x >= q50]
print("pieces", len(pc), "Mb", sum(v[2] - v[1] for v in pc.values()) / 1e6, "kept windows", len(keep))
tot = {"S": 0, "P": 0, "win_den": 0, "win_vin": 0, "win_kg": 0}
for ch in [str(i) for i in range(1, 23)]:
    rd = idx("den", DEN, ch); rv = idx("vin", L.VIN, ch); rk = idx("kg", L.KG, ch)
    for v in pc.values():
        if v[0] == ch: tot[v[3]] += L.est_bytes(rd, ch, v[1], v[2])
    for w in keep:
        if w["ch"] == ch:
            tot["win_den"] += L.est_bytes(rd, ch, w["s0"], w["s0"] + 10000); tot["win_vin"] += L.est_bytes(rv, ch, w["s0"], w["s0"] + 10000); tot["win_kg"] += L.est_bytes(rk, ch, w["s0"], w["s0"] + 10000)
print({k: round(v / 1e9, 3) for k, v in tot.items()}, "index bytes so far %.3f GB" % (L.used() / 1e9))
json.dump(dict(q50=q50, keep=keep), open(SC + "keep_windows.json", "w"))
