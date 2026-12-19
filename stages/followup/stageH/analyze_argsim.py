# Analysis of the inferred-ARG simulations (stage H3 part 2). UNTESTED-HYPOTHESIS WORK.
import numpy as np, glob, os, json
H = "/workspace/ghost-dna/followup/stageH/"
k = np.arange(101); x = k / 100; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def amat(d): q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
def err(T, e1, e2): T = T @ amat(e2); return (1 - e1) * T + e1 * T[..., ::-1, ::-1] if e1 > 0 else T
def flip(T, e1): return (1 - e1) * T + e1 * T[..., ::-1] if e1 > 0 else T
def cs(T): return 0.5 * T[..., 1] + T[..., 2]
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
MODES = {"arch_E0": lambda T: cs(T), "arch_LIT": lambda T: cs(err(T, .01, .006)), "unf_E0": lambda T: T.sum(-1), "unf_LIT": lambda T: flip(T.sum(-1), .01)}
KEYS = ["true", "inf", "sm25", "sm40", "sm60", "sm90"]; out = {}; NBOOT = 2000
for d in sorted(glob.glob(H + "scratch/argreps/*")):
    m = os.path.basename(d); fs = [f for f in sorted(glob.glob(d + "/rep*.npz")) if "tmp" not in f]
    if len(fs) < 3: continue
    R = [dict(np.load(f)) for f in fs]; nrep = len(R); res = {"reps": nrep, "Mb": nrep * 80, "infer_sec_per_rep": float(np.mean([r["timing"][0] for r in R])), "date_sec_per_rep": float(np.mean([r["timing"][1] for r in R]))}
    rng = np.random.default_rng(3); boots = [rng.integers(0, nrep, nrep) for _ in range(NBOOT)]
    for key in KEYS:
        n_u = np.array([len(r["S_%s_bp" % key]) for r in R]); r0 = {"units": int(n_u.sum()), "reps_with_zero_units": int((n_u == 0).sum()), "frac_reps_zero": float((n_u == 0).mean()),
                                                                   "shared_frac_pct": float(100 * np.mean([r["S_%s_frac" % key][0] for r in R]))}
        if key != "true":
            tp, nt, ni = np.sum([r["recall_" + key] for r in R], 0); r0["recall_vs_true_calls"] = float(tp / max(nt, 1)); r0["precision_vs_true_calls"] = float(tp / max(ni, 1))
        for mode, f in MODES.items():
            Ci = np.array([f(r["S_%s_Tin" % key]).sum(0) if len(r["S_%s_bp" % key]) else np.zeros(101) for r in R]); Cc = np.array([f(r["S_%s_Tc" % key]).sum(0) if len(r["S_%s_bp" % key]) else np.zeros(101) for r in R])
            g = exc(Ci.sum(0)) - exc(Cc.sum(0)); bb = np.array([exc(Ci[b].sum(0)) - exc(Cc[b].sum(0)) for b in boots]); bb = bb[np.isfinite(bb)]
            r0[mode] = dict(gap=float(g), ci=[float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))] if len(bb) > 100 else [None, None], excess_in=float(exc(Ci.sum(0))), excess_ctrl=float(exc(Cc.sum(0))))
        res[key] = r0
    if "truth_Tin" in R[0]:
        Ci = np.array([cs(err(r["truth_Tin"], .01, .006)).sum(0) if len(r["truth_Tin"]) else np.zeros(101) for r in R]); Cc = np.array([cs(err(r["truth_Tc"], .01, .006)).sum(0) if len(r["truth_Tc"]) else np.zeros(101) for r in R])
        res["truth_ghost_tracts_arch_LIT"] = float(exc(Ci.sum(0)) - exc(Cc.sum(0)))
    out[m] = res
json.dump(out, open(H + "results/stageH3_argsim.json", "w"), indent=1)
for m, v in out.items():
    print(m, v["reps"], "reps; infer %.0fs date %.0fs per rep" % (v["infer_sec_per_rep"], v["date_sec_per_rep"]), "truth-ghost gap", v.get("truth_ghost_tracts_arch_LIT"))
    for key in KEYS:
        r0 = v[key]; f = lambda md: "%.2f [%s]" % (r0[md]["gap"], ",".join("%.2f" % c if c is not None else "na" for c in r0[md]["ci"]))
        print("  %-5s shared %.3f%% units %d zero-reps %.2f | arch_LIT %s | unf_E0 %s | rec %s prec %s" % (key, r0["shared_frac_pct"], r0["units"], r0["frac_reps_zero"], f("arch_LIT"), f("unf_E0"), "%.2f" % r0["recall_vs_true_calls"] if "recall_vs_true_calls" in r0 else "-", "%.2f" % r0["precision_vs_true_calls"] if "precision_vs_true_calls" in r0 else "-"))
