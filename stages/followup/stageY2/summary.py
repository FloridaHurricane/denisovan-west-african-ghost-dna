import sys, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt
from scipy.stats import fisher_exact
Y2 = "/workspace/ghost-dna/followup/stageY2/"; SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"; SC = Y2 + "scratch/reg/"
drv = ['chr1_153520','chr2_139957','chr2_213525','chr5_35539','chr5_105089','chr9_117892','chr9_118072','chr10_64745','chr10_120660','chr11_127670','chr15_59732','chr15_60147','chr17_39008','chr20_6371','chr21_24805','chr10_D']
BW = json.load(open(Y2 + "results/baseline_windows.json"))["chosen"]
def run(path, lo=None, hi=None):
    z = np.load(path); pos = z["pos"]; Hall = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]
    if lo is None: lo = pos.min(); hi = pos.max()
    return Dt.detect(Hall, pos, lo, hi)
def flags(det):
    q = Dt.qualifying(det); a = [c for c in q if c["kind"] == "African-only"]
    # loose African-only (Stage Y rule): Pan>=1% and outside Africa <=0.5%
    lo_ = [c for c in q if c["PanAfrican"][0] / c["PanAfrican"][1] >= 0.01 and c["OutOfAfrica"][0] / c["OutOfAfrica"][1] <= 0.005]
    na = [c for c in q if c["kind"] == "non-African"]
    big = [c for c in a if c["ratio"] >= 3]; long_ = [c for c in a if c.get("tract_kb", 0) >= 25 and c.get("n_diag_sites", 0) >= 20]
    dlike = [c for c in a if c["ratio"] >= 3 and c.get("tract_kb", 0) >= 25 and c.get("n_diag_sites", 0) >= 20]
    return dict(S=det["S"], L=det["L"], afr2=len(a) > 0, afr2_loose=len(lo_) > 0, afr3=len(big) > 0, afr2_long=len(long_) > 0, afr3_long=len(dlike) > 0, nonafr2=len(na) > 0, n_afr_blocks=len(a))
R = {"drivers": {}, "baseline": {}}
for nm in drv:
    p = SL + nm + ".npz"; z = np.load(p); pos = z["pos"]
    if nm == "chr10_D": mid = (64664651 + 64698911) // 2
    else: mid = (int(pos.min()) + int(pos.max())) // 2
    R["drivers"][nm] = flags(run(p, mid - 20000, mid + 20000))
for w in BW: R["baseline"][w["name"]] = flags(run(SC + w["name"] + ".npz"))
keys = ["afr2", "afr2_loose", "afr3", "afr2_long", "afr3_long", "nonafr2"]
Sd = [v["S"] for v in R["drivers"].values()]; print("driver sites per 40kb:", sorted(Sd))
lo, hi = min(Sd), max(Sd); match = [k for k, v in R["baseline"].items() if lo <= v["S"] <= hi]; print("diversity-matched baseline windows:", len(match), "of 40")
tab = {}
for key in keys:
    d = sum(v[key] for v in R["drivers"].values()); b = sum(v[key] for v in R["baseline"].values()); bm = sum(R["baseline"][k][key] for k in match)
    f = fisher_exact([[d, 16 - d], [b, 40 - b]])[1]; fm = fisher_exact([[d, 16 - d], [bm, len(match) - bm]])[1]
    tab[key] = dict(drivers=d, baseline=b, baseline_matched=bm, n_matched=len(match), p_all=f, p_matched=fm); print(key, "drivers %d/16 | random %d/40 (%.0f%%) | matched %d/%d | Fisher p=%.3g (matched %.3g)" % (d, b, 100 * b / 40, bm, len(match), f, fm))
# Wilson interval for random rate
def wil(k, n, z=1.96): p = k / n; c = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return c - h, c + h
print("random afr2 95%% interval: %.0f%%-%.0f%%" % tuple(100 * x for x in wil(sum(v["afr2"] for v in R["baseline"].values()), 40)))
print("per-driver:", {k: [int(v[x]) for x in keys] for k, v in R["drivers"].items()})
print("blocks per window drivers mean %.2f baseline mean %.2f" % (np.mean([v["n_afr_blocks"] for v in R["drivers"].values()]), np.mean([v["n_afr_blocks"] for v in R["baseline"].values()])))
json.dump(dict(R=R, tab=tab, match=match), open(Y2 + "results/stageY2_baseline_compare.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
# ---- archaic verdict tally ----
A = json.load(open(Y2 + "results/stageY2_block_archaic.json")); B = json.load(open(Y2 + "results/stageY2_baseline_block_archaic.json"))
def rel(b): return b["kind"] in ("African-only", "non-African")
def vtag(b):
    v = b["verdict"]; d = b["metrics"]["diag_allele_shared"]; nd = d["den"][1]
    return v, nd
print("\nDRIVER BLOCKS (African-only / non-African, ratio>=2)")
for nm, r in A.items():
    for b in r["blocks"]:
        if not rel(b): continue
        m = b["metrics"]; dn = m["den"]; vi = m["vin"]
        print("%-13s %-12s n=%3d x%.1f Pan %4.1f%% OOA %d/%d Pap %d/%d tract %s diag %s | DenMM %.3f (ord %.3f) VinMM %.3f (ord %.3f) | share Den %.2f Vin %.2f (n=%d) | %s" % (nm, b["kind"], b["n"], b["ratio"], 100 * b["PanAfrican"][0] / b["PanAfrican"][1], b["OutOfAfrica"][0], b["OutOfAfrica"][1], b["Papuan"][0], b["Papuan"][1], None if b["tract_kb"] is None else round(b["tract_kb"], 1), m["diag_allele_shared"]["den"][1], dn["block"] or -1, (dn["ordinary_african"] + dn["ordinary_nonafrican"]) / 2 if dn["ordinary_african"] is not None else -1, vi["block"] or -1, (vi["ordinary_african"] + vi["ordinary_nonafrican"]) / 2 if vi["ordinary_african"] is not None else -1, m["diag_allele_shared"]["den"][0] or -1, m["diag_allele_shared"]["vin"][0] or -1, m["diag_allele_shared"]["den"][1], b["verdict"]))
