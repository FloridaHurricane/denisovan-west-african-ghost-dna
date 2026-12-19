# Analysis of the stage H4 inferred-ARG simulations with an explicit Neanderthal (Vindija) label. UNTESTED-HYPOTHESIS WORK.
import numpy as np, glob, os, json
H = "/workspace/ghost-dna/followup/stageH/"
k = np.arange(101); x = k / 100; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def amat(d): q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
def err(T, e1, e2): T = T @ amat(e2); return (1 - e1) * T + e1 * T[..., ::-1, ::-1] if e1 > 0 else T
def flip(T, e1): return (1 - e1) * T + e1 * T[..., ::-1] if e1 > 0 else T
def cs(T): return 0.5 * T[..., 1] + T[..., 2]
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
MODES = {"arch_LIT": lambda T: cs(err(T, .01, .006)), "arch_E0": lambda T: cs(T), "unf_E0": lambda T: T.sum(-1), "unf_LIT": lambda T: flip(T.sum(-1), .01)}
VARS = ["true", "inf", "sm40", "sm60", "sm90", "sm120", "sm150"]; LABS = ["tl", "v6", "v9", "v12", "v17"]; out = {}; NBOOT = 2000
def ci(b): b = np.array(b); b = b[np.isfinite(b)]; return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))] if len(b) > 100 else [None, None]
def archfrac(T):   # fraction of YRI-polymorphic sites carrying a Vindija-derived allele, and Vindija-derived polymorphic sites
    P = T[..., 1:100, :]; n = P.sum((-1, -2)) if False else P.sum(); a = P[..., 1:].sum(); return a, n
for d in sorted(glob.glob(H + "scratch/argreps4/*")):
    m = os.path.basename(d); fs = [f for f in sorted(glob.glob(d + "/rep*.npz")) if "tmp" not in f]
    if len(fs) < 3: continue
    R = [dict(np.load(f)) for f in fs]; nrep = len(R); res = {"reps": nrep, "Mb": nrep * 80, "infer_sec_per_rep": float(np.mean([r["timing"][0] for r in R])), "date_sec_per_rep": float(np.mean([r["timing"][1] for r in R]))}
    lq = np.sum([r["lq"] for r in R], 0); res["label_quality"] = {t: {l: dict(labelled_bp=float(lq[ti, li, 0]), precision=float(lq[ti, li, 1] / max(lq[ti, li, 0], 1)), recall=float(lq[ti, li, 1] / max(lq[ti, li, 2], 1))) for li, l in enumerate(("v6", "v9", "v12", "v17"))} for ti, t in enumerate(("true_tree", "inferred_tree"))}
    rng = np.random.default_rng(4); boots = [rng.integers(0, nrep, nrep) for _ in range(NBOOT)]
    for v in VARS:
        for lab in LABS:
            key = v + "_" + lab; n_u = np.array([len(r["S_%s_bp" % key]) for r in R])
            r0 = {"units": int(n_u.sum()), "frac_reps_zero": float((n_u == 0).mean()), "shared_frac_pct": float(100 * np.mean([r["S_%s_frac" % key][0] for r in R]))}
            tp, nt_, ni = np.sum([r["rec_%s_%s" % (v, lab)] for r in R], 0); r0["recall_vs_true_tree_same_label"] = float(tp / max(nt_, 1)); r0["precision_vs_true_tree_same_label"] = float(tp / max(ni, 1))
            C = {}
            for mode, f in MODES.items():
                Ci = np.array([f(r["S_%s_Tin" % key]).sum(0) if len(r["S_%s_bp" % key]) else np.zeros(101) for r in R]); Cc = np.array([f(r["S_%s_Tc" % key]).sum(0) if len(r["S_%s_bp" % key]) else np.zeros(101) for r in R]); C[mode] = (Ci, Cc)
                g = exc(Ci.sum(0)) - exc(Cc.sum(0)); bb = [exc(Ci[b].sum(0)) - exc(Cc[b].sum(0)) for b in boots]
                r0[mode] = dict(gap=float(g), ci=ci(bb), excess_in=float(exc(Ci.sum(0))), excess_ctrl=float(exc(Cc.sum(0))))
            # filter effect (same error model) with bootstrap
            for a_, u_, nm_ in (("arch_LIT", "unf_LIT", "filter_effect_LIT"), ("arch_E0", "unf_E0", "filter_effect_E0")):
                g = lambda b: (exc(C[a_][0][b].sum(0)) - exc(C[a_][1][b].sum(0))) - (exc(C[u_][0][b].sum(0)) - exc(C[u_][1][b].sum(0)))
                r0[nm_] = dict(gap=float(g(np.arange(nrep))), ci=ci([g(b) for b in boots]))
            # Vindija-derived enrichment in shared units relative to controls (sim analogue of H1b): fraction of YRI-polymorphic sites carrying a Vindija-derived allele
            def enr(b):
                ai = sum(R[i]["S_%s_Tin" % key][:, 1:100, 1:].sum() for i in b); ni = sum(R[i]["S_%s_Tin" % key][:, 1:100, :].sum() for i in b)
                ac = sum(R[i]["S_%s_Tc" % key][:, 1:100, 1:].sum() for i in b); nc = sum(R[i]["S_%s_Tc" % key][:, 1:100, :].sum() for i in b)
                return (ai / ni) / (ac / nc) if ni > 0 and nc > 0 and ac > 0 else np.nan
            r0["vindija_frac_ratio_polymorphic"] = dict(ratio=float(enr(np.arange(nrep))), ci=ci([enr(b) for b in boots]))
            def dens(b):
                ai = sum(R[i]["S_%s_Tin" % key][:, 1:100, 1:].sum() for i in b); bi = sum(R[i]["S_%s_bp" % key].sum() for i in b)
                ac = sum(R[i]["S_%s_Tc" % key][:, 1:100, 1:].sum() for i in b)
                return (ai / bi) / (ac / (10 * bi)) if bi > 0 and ac > 0 else np.nan
            r0["vindija_density_ratio"] = dict(ratio=float(dens(np.arange(nrep))), ci=ci([dens(b) for b in boots]))
            res[key] = r0
    if "truth_Tin" in R[0]:
        Ci = np.array([cs(err(r["truth_Tin"], .01, .006)).sum(0) if len(r["truth_Tin"]) else np.zeros(101) for r in R]); Cc = np.array([cs(err(r["truth_Tc"], .01, .006)).sum(0) if len(r["truth_Tc"]) else np.zeros(101) for r in R])
        res["truth_ghost_tracts_arch_LIT"] = float(exc(Ci.sum(0)) - exc(Cc.sum(0)))
    out[m] = res
json.dump(out, open(H + "results/stageH4_argsim.json", "w"), indent=1)
f2 = lambda r0, md: "%+.2f[%s]" % (r0[md]["gap"], ",".join("%.2f" % c if c is not None else "na" for c in r0[md]["ci"]))
for m, v in out.items():
    print(m, v["reps"], "reps; infer %.0fs date %.0fs" % (v["infer_sec_per_rep"], v["date_sec_per_rep"]), "truth-ghost", v.get("truth_ghost_tracts_arch_LIT"))
    print("  label quality", {t: {l: "p%.2f/r%.2f/%.0fMb" % (q["precision"], q["recall"], q["labelled_bp"] / 1e6) for l, q in d_.items()} for t, d_ in v["label_quality"].items()})
    for var in VARS:
        for lab in LABS:
            r0 = v[var + "_" + lab]
            print("  %-5s %-3s shared %.2f%% u%-4d z%.2f | arch_LIT %s | unf_E0 %s | unf_LIT %s | filt_eff_LIT %s | vindFrac %.2f dens %.2f | prec %.2f rec %.2f" % (var, lab, r0["shared_frac_pct"], r0["units"], r0["frac_reps_zero"], f2(r0, "arch_LIT"), f2(r0, "unf_E0"), f2(r0, "unf_LIT"), f2(r0, "filter_effect_LIT"), r0["vindija_frac_ratio_polymorphic"]["ratio"], r0["vindija_density_ratio"]["ratio"], r0["precision_vs_true_tree_same_label"], r0["recall_vs_true_tree_same_label"]))
