# Stage O analysis (UNTESTED-HYPOTHESIS WORK): private vs shared Vindija-minus-Denisova difference in A under Denisovan-only effects. Jackknife blocks = 5-Mb chunks.
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageO"); import sim_O as S
O = S.O
def st(rows, r):
    o = sum(x[r]["N_out"] for x in rows); i = sum(x[r]["N_in"] for x in rows); h = sum(x[r]["N_H"] for x in rows); return np.array([(o - i) / max(o + i, 1), o / max(h, 1)])
res = {}
for (m, name, kind, p) in S.cfgs():
    fs = sorted(glob.glob(S.OUT + "%s__%s_*.json" % (m, name)))
    if not fs: continue
    D = [json.load(open(x)) for x in fs]; pig = sum(d["pi_sum"] for d in D) / sum(d["bp"] for d in D)
    allrows = [(k, x) for k, d in enumerate(D) for x in d["rows"] if x["vin"] is not None]
    thr = np.percentile([x["dxy"] / pig for _, x in allrows], 50); deep = [(k, x) for k, x in allrows if x["dxy"] / pig >= thr]
    cls = {"shared": [(k, x) for k, x in deep if x["minor_nonafr"] >= 0.02], "private": [(k, x) for k, x in deep if x["minor_nonafr"] < 0.01]}; nch = len(D)
    def stats(excl=None):
        v = []
        for cn in ("private", "shared"):
            rr = [x for k, x in cls[cn] if k != excl]; dv = st(rr, "vin"); dd = st(rr, "den"); v += [dd[0], dd[1], dv[0], dv[1], dv[0] - dd[0]]
        v.append(v[4] - v[9]); return np.array(v)
    names = ["priv_A_den", "priv_R_den", "priv_A_vin", "priv_R_vin", "priv_dA", "sh_A_den", "sh_R_den", "sh_A_vin", "sh_R_vin", "sh_dA", "diff_dA_priv_minus_shared"]
    v0 = stats(); J = np.array([stats(k) for k in range(nch)]); se = np.sqrt((nch - 1) / nch * ((J - J.mean(0)) ** 2).sum(0))
    res["%s|%s" % (m, name)] = dict(model=m, name=name, kind=kind, params=p, chunks=nch, n_private=len(cls["private"]), n_shared=len(cls["shared"]), **{n_: dict(v=float(a), se=float(b)) for n_, a, b in zip(names, v0, se)})
json.dump(res, open(O + "results/stageO_denisova_sim.json", "w"), indent=1, default=float)
for k, o in res.items():
    print("%-44s ch%2d priv n%3d: A den %+.2f vin %+.2f dA %+.2f(%.2f) | shared n%3d: A den %+.2f vin %+.2f dA %+.2f(%.2f) | priv-shared %+.2f(%.2f)" % (k, o["chunks"], o["n_private"], o["priv_A_den"]["v"], o["priv_A_vin"]["v"], o["priv_dA"]["v"], o["priv_dA"]["se"],
          o["n_shared"], o["sh_A_den"]["v"], o["sh_A_vin"]["v"], o["sh_dA"]["v"], o["sh_dA"]["se"], o["diff_dA_priv_minus_shared"]["v"], o["diff_dA_priv_minus_shared"]["se"]))
