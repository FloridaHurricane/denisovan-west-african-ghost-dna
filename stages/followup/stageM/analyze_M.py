# Stage M analysis (UNTESTED-HYPOTHESIS WORK): polarity A, N_out/N_H, paired Vindija-minus-Denisova difference and a D&S-style gap proxy per gene-flow configuration.
# Blocks for the jackknife = 5-Mb simulation chunks. Depth q50 on each configuration's own windows (stage I design).
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageM"); import sim_M as S
M = "/workspace/ghost-dna/followup/stageM/"; OUT = S.OUT
def st(rows, r):
    o = sum(x[r]["N_out"] for x in rows); i = sum(x[r]["N_in"] for x in rows); h = sum(x[r]["N_H"] for x in rows); return np.array([(o - i) / max(o + i, 1), o / max(h, 1)])
def exc(c): mid, hi = c; return (hi / 43.0) / (mid / 129.0) if mid > 0 else np.nan
def gapv(cnt, sel):   # cnt: windows x 6 ; sel boolean over windows (shared deep) ; returns gap for filters all, vin, den
    out = []
    for j in range(3):
        a = cnt[sel][:, 2 * j:2 * j + 2].sum(0); b = cnt[~sel][:, 2 * j:2 * j + 2].sum(0); out.append(exc(a) - exc(b))
    return np.array(out)
res = {}
for (m, name, t, f) in S.cfgs():
    fs = sorted(glob.glob(OUT + "%s__%s_*.json" % (m, name)))
    if not fs: continue
    D = [json.load(open(x)) for x in fs]; pig = sum(d["pi_sum"] for d in D) / sum(d["bp"] for d in D)
    allrows = [(k, x) for k, d in enumerate(D) for x in d["rows"] if x["vin"] is not None]
    thr = np.percentile([x["dxy"] / pig for _, x in allrows], 50)
    deep = [(k, x) for k, x in allrows if x["dxy"] / pig >= thr]
    cls = {"shared": [(k, x) for k, x in deep if x["minor_nonafr"] >= 0.02], "private": [(k, x) for k, x in deep if x["minor_nonafr"] < 0.01]}
    nch = len(D); o = dict(model=m, name=name, t_ka=t, f=f, chunks=nch)
    for cn, L in cls.items():
        def stats(excl=None):
            rr = [x for k, x in L if k != excl]; dv = st(rr, "vin"); dd = st(rr, "den"); return np.concatenate([dd, dv, dv - dd])
        v0 = stats(); J = np.array([stats(k) for k in range(nch)]); se = np.sqrt((nch - 1) / nch * ((J - J.mean(0)) ** 2).sum(0))
        names = ["A_den", "R_den", "A_vin", "R_vin", "dA_vin_minus_den", "dR_vin_minus_den"]
        o[cn] = dict(n=len(L), **{n_: dict(v=float(a), se=float(b)) for n_, a, b in zip(names, v0, se)})
    def gaps(excl=None):
        g = []
        for k in range(nch):
            if k == excl: continue
        cnt = np.concatenate([np.array(D[k]["cnt"]) for k in range(nch) if k != excl]); sel = np.zeros(len(cnt), bool); off = 0; offs = []
        base = 0; idx = []
        for k in range(nch):
            if k == excl: continue
            idx.append(k)
        pos = 0
        for k in idx:
            n_ = len(D[k]["cnt"]); 
            for kk, x in cls["shared"]:
                if kk == k: sel[pos + x["wi"]] = True
            pos += n_
        return gapv(cnt, sel)
    g0 = gaps(); Jg = np.array([gaps(k) for k in range(nch)]); seg = np.sqrt((nch - 1) / nch * ((Jg - Jg.mean(0)) ** 2).sum(0))
    o["gap"] = {n_: dict(v=float(g0[i]), se=float(seg[i])) for i, n_ in enumerate(("unfiltered", "vindija", "denisova"))}
    res["%s|%s" % (m, name)] = o
json.dump(res, open(M + "results/stageM_geneflow.json", "w"), indent=1)
for k, o in res.items():
    p = o["private"]; s = o["shared"]; g = o["gap"]
    print("%-36s ch%2d priv n%3d A den %+.2f vin %+.2f dA %+.2f(%.2f) R den %.2f vin %.2f | shared n%3d dA %+.2f(%.2f) A den %+.2f | gap unf %+.2f vin %+.2f den %+.2f" % (k, o["chunks"], p["n"], p["A_den"]["v"], p["A_vin"]["v"], p["dA_vin_minus_den"]["v"], p["dA_vin_minus_den"]["se"], p["R_den"]["v"], p["R_vin"]["v"], s["n"], s["dA_vin_minus_den"]["v"], s["dA_vin_minus_den"]["se"], s["A_den"]["v"], g["unfiltered"]["v"], g["vindija"]["v"], g["denisova"]["v"]))
