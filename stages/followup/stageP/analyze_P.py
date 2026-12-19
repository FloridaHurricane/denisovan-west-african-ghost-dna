# Stage P analysis (UNTESTED HYPOTHESIS): private vs TRACE-like shared Vindija-minus-Denisova dA per combined-model configuration, and a joint fit to the real San+Mbuti targets.
# Real targets (stages N, L2; San+Mbuti, 95% CI half-widths / 1.96 = SE): private dA +0.25 [+0.05,+0.44]; TRACE shared_all6 dA -0.03 [-0.17,+0.11]; absolute A: private Den +0.30 [+0.04,+0.56],
# private Vin +0.54 [+0.35,+0.74]; TRACE Den +0.33 [+0.13,+0.54], Vin +0.30 [+0.12,+0.49]. Jackknife blocks = 5-Mb chunks.
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageP"); import sim_P as S
from math import erf, sqrt
TG = {"priv_dA": (0.25, 0.098), "trace_dA": (-0.03, 0.071), "priv_A_den": (0.30, 0.133), "priv_A_vin": (0.54, 0.102), "trace_A_den": (0.33, 0.107), "trace_A_vin": (0.30, 0.093)}
def st(rows, r):
    o = sum(x[r]["N_out"] for x in rows); i = sum(x[r]["N_in"] for x in rows); h = sum(x[r]["N_H"] for x in rows); return (o - i) / max(o + i, 1)
def chi_p(c, k):   # chi-square survival function for k = 2 or 6 dof (closed forms)
    if k == 2: return float(np.exp(-c / 2))
    from scipy.stats import chi2; return float(chi2.sf(c, k))
CL = {"private": lambda x: x["minor_nonafr"] < 0.01, "freq_shared": lambda x: x["minor_nonafr"] >= 0.02, "trace_strict": lambda x: x["trace_frac37"] >= 0.5, "trace_loose": lambda x: x["trace_frac"] >= 0.5}
res = {}
for (m, name, p) in S.cfgs():
    fs = sorted(glob.glob(S.OUT + "%s__%s_*.json" % (m, name)))
    if not fs: continue
    D = [json.load(open(x)) for x in fs]; pig = sum(d["pi_sum"] for d in D) / sum(d["bp"] for d in D); nch = len(D)
    allrows = [(k, x) for k, d in enumerate(D) for x in d["rows"] if x["vin"] is not None]
    thr = np.percentile([x["dxy"] / pig for _, x in allrows], 50); deep = [(k, x) for k, x in allrows if x["dxy"] / pig >= thr]
    cls = {c: [(k, x) for k, x in deep if f(x)] for c, f in CL.items()}
    gf = np.mean([d["shared_frac"] for d in D], 0)
    def stats(excl=None):
        v = {}
        for c in CL:
            rr = [x for k, x in cls[c] if k != excl]
            if len(rr) < 5: v[c + "_A_den"] = v[c + "_A_vin"] = v[c + "_dA"] = np.nan; continue
            a_d = st(rr, "den"); a_v = st(rr, "vin"); v[c + "_A_den"] = a_d; v[c + "_A_vin"] = a_v; v[c + "_dA"] = a_v - a_d
        return v
    v0 = stats(); keys = list(v0); J = np.array([[stats(k)[q] for q in keys] for k in range(nch)])
    se = np.sqrt((nch - 1) / nch * ((J - J.mean(0)) ** 2).sum(0)); o = dict(model=m, name=name, params=p, chunks=nch, genome_shared_frac=[float(x) for x in gf], n={c: len(cls[c]) for c in CL})
    for q, s_ in zip(keys, se): o[q] = dict(v=float(v0[q]), se=float(s_))
    for tc in ("trace_strict", "trace_loose"):
        z = {}
        for tn, q in (("priv_dA", "private_dA"), ("trace_dA", tc + "_dA")):
            if np.isnan(v0[q]): z[tn] = np.nan; continue
            z[tn] = (v0[q] - TG[tn][0]) / np.hypot(TG[tn][1], o[q]["se"])
        c2 = z["priv_dA"] ** 2 + z["trace_dA"] ** 2; o["fit2_" + tc] = dict(z_priv=float(z["priv_dA"]), z_trace=float(z["trace_dA"]), chi2=float(c2), p=chi_p(c2, 2) if not np.isnan(c2) else None)
        zz = [z["priv_dA"], z["trace_dA"]]
        for tn, q in (("priv_A_den", "private_A_den"), ("priv_A_vin", "private_A_vin"), ("trace_A_den", tc + "_A_den"), ("trace_A_vin", tc + "_A_vin")):
            zz.append(np.nan if np.isnan(v0[q]) else (v0[q] - TG[tn][0]) / np.hypot(TG[tn][1], o[q]["se"]))
        c6 = float(np.sum(np.square(zz))); o["fit6_" + tc] = dict(chi2=c6, p=chi_p(c6, 6) if not np.isnan(c6) else None)
    res["%s|%s" % (m, name)] = o
json.dump(res, open(S.PD + "results/stageP_combined.json", "w"), indent=1, default=float)
f = lambda d: "%+.2f(%.2f)" % (d["v"], d["se"]) if not np.isnan(d["v"]) else "   n/a    "
for k, o in res.items():
    a = o["fit2_trace_strict"]; b = o["fit2_trace_loose"]
    print("%-30s ch%2d gen%%[%.1f,%.1f] n[p%3d s%3d l%3d] privdA %s | strict %s | loose %s | chi2 strict %5.2f(p=%s) loose %5.2f(p=%s)" % (k, o["chunks"], 100 * o["genome_shared_frac"][1], 100 * o["genome_shared_frac"][0], o["n"]["private"], o["n"]["trace_strict"], o["n"]["trace_loose"], f(o["private_dA"]), f(o["trace_strict_dA"]), f(o["trace_loose_dA"]),
          a["chi2"], "%.2f" % a["p"] if a["p"] is not None else "na", b["chi2"], "%.2f" % b["p"] if b["p"] is not None else "na"))
