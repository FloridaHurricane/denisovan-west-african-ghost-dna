# Stage K: paired 1-Mb block jackknife of (Vindija - Denisova) for A and N_out/N_H on the same windows (UNTESTED-HYPOTHESIS WORK).
import json, numpy as np, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageK")
K = "/workspace/ghost-dna/followup/stageK/"
import analyze_K_pol as A   # re-runs the real-data part (cheap) and gives rows/SETS
def st(s, r):
    o = sum(x[r]["N_out"] for x in s); i = sum(x[r]["N_in"] for x in s); h = sum(x[r]["N_H"] for x in s); return np.array([(o - i) / max(o + i, 1), o / max(h, 1)])
res = {}
for nm, c in A.SETS.items():
    s = [x for x in A.rows if c(x)]
    if len(s) < 10: continue
    d0 = st(s, "vin") - st(s, "den"); blk = {}
    for x in s: blk.setdefault((x["ch"], x["s0"] // 1000000), []).append(x)
    ks = list(blk); n = len(ks); J = np.array([st([x for k2 in ks if k2 != k_ for x in blk[k2]], "vin") - st([x for k2 in ks if k2 != k_ for x in blk[k2]], "den") for k_ in ks])
    se = np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0))
    res[nm] = dict(n=len(s), dA_vin_minus_den=float(d0[0]), dA_ci95=[float(d0[0] - 1.96 * se[0]), float(d0[0] + 1.96 * se[0])], dR_vin_minus_den=float(d0[1]), dR_ci95=[float(d0[1] - 1.96 * se[1]), float(d0[1] + 1.96 * se[1])])
json.dump(res, open(K + "results/stageK_polarity_vin_minus_den.json", "w"), indent=1)
for k, v in res.items(): print("%-24s n %3d  dA %+.2f [%+.2f,%+.2f]  d(out/H) %+.2f [%+.2f,%+.2f]" % (k, v["n"], v["dA_vin_minus_den"], *v["dA_ci95"], v["dR_vin_minus_den"], *v["dR_ci95"]))
