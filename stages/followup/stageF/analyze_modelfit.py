# Stage F analysis: gap (excess in called shared units - matched controls) per model, overall and in strata of the
# called crossing branch's upper time (t2, "old") and length (span, "confidence" proxy). Bootstrap over replicates.
import numpy as np, glob, os, json, sys
F = "/workspace/ghost-dna/followup/stageF/"
k = np.arange(101); x = k / 100; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def amat(d): q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
def err(T, e1, e2): T = T @ amat(e2); return (1 - e1) * T + e1 * T[..., ::-1, ::-1] if e1 > 0 else T
def cs(T): return 0.5 * T[..., 1] + T[..., 2]
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
OBS = {"all": [-0.24, -0.40, -0.05], "conf_high": [-0.37, -0.62, -0.04], "conf_minpop95": [-0.51, -0.74, -0.14], "old": [-0.39, -0.71, -0.01], "young": [-0.09, -0.32, 0.20]}
out = {"observed_stageE": OBS}; NB = 2000
for d in sorted(glob.glob(F + "scratch/reps/*")):
    m = os.path.basename(d); fs = [f for f in sorted(glob.glob(d + "/rep*.npz")) if "tmp" not in f]
    if len(fs) < 5: continue
    R = [dict(np.load(f)) for f in fs]; nrep = len(R); res = {"reps": nrep, "Mb_simulated": nrep * 80}
    for key in ("shared", "truth"):
        rep = np.concatenate([np.full(len(r[key + "_bp"]), i) for i, r in enumerate(R)])
        if len(rep) == 0: res[key] = {"units": 0, "reps_with_zero_units": nrep, "frac_reps_zero_units": 1.0}; continue
        bp = np.concatenate([r[key + "_bp"] for r in R]); t2 = np.concatenate([r[key + "_t2"] for r in R]); sp = np.concatenate([r[key + "_sp"] for r in R])
        nz = int(sum(1 for r in R if len(r[key + "_bp"]) == 0)); r0 = {"reps_with_zero_units": nz, "frac_reps_zero_units": nz / nrep, "units": int(len(rep)), "units_per_80Mb": len(rep) / nrep, "shared_frac": float(bp.sum() / (nrep * 80e6))}
        for sc, e1, e2 in (("E0", 0, 0), ("LIT", 0.01, 0.006)):
            Ci = cs(err(np.concatenate([r[key + "_Tin"] for r in R]), e1, e2)); Cc = cs(err(np.concatenate([r[key + "_Tc"] for r in R]), e1, e2))
            strata = {"all": np.ones(len(rep), bool)}
            if key == "shared" and len(rep) >= 9:
                for nm, v in (("old", t2), ("conf", sp)):
                    q1, q2 = np.nanpercentile(v, [100 / 3, 200 / 3]); strata[nm + "_low"] = v <= q1; strata[nm + "_high"] = v > q2
            rr = {}
            rng = np.random.default_rng(7)
            boots = [rng.integers(0, nrep, nrep) for _ in range(NB)]
            byrep = [np.where(rep == i)[0] for i in range(nrep)]
            for nm, msk in strata.items():
                g = exc(Ci[msk].sum(0)) - exc(Cc[msk].sum(0)); bd = []
                for ii in boots:
                    idx = np.concatenate([byrep[j] for j in ii]); idx = idx[msk[idx]]
                    if len(idx) == 0: continue
                    bd.append(exc(Ci[idx].sum(0)) - exc(Cc[idx].sum(0)))
                bd = np.array(bd); bd = bd[np.isfinite(bd)]
                rr[nm] = {"n_units": int(msk.sum()), "excess_in": float(exc(Ci[msk].sum(0))), "excess_ctrl": float(exc(Cc[msk].sum(0))), "gap": float(g),
                          "ci95": [float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))] if len(bd) > 100 else [None, None], "p_gap_lt0": float((bd < 0).mean()) if len(bd) else None}
                # sampling spread at the real study size: per-unit-resampled gap for 514 units (single-study scatter)
                if nm == "all" and len(rep) >= 20:
                    rs = np.random.default_rng(11); gg = []
                    for _ in range(1000):
                        ii = rs.integers(0, len(rep), 514); gg.append(exc(Ci[ii].sum(0)) - exc(Cc[ii].sum(0)))
                    gg = np.array(gg); rr[nm]["study_size_514_central95"] = [float(np.percentile(gg, 2.5)), float(np.percentile(gg, 97.5))]; rr[nm]["p_study_le_-0.24"] = float((gg <= -0.24).mean())
            if key == "shared" and "old_high" in rr: rr["old_minus_young"] = rr["old_high"]["gap"] - rr["old_low"]["gap"]; rr["conf_high_minus_low"] = rr["conf_high"]["gap"] - rr["conf_low"]["gap"]
            r0[sc] = rr
        if key == "shared":
            r0["t2_median_gen"] = float(np.nanmedian(t2)); r0["span_median_gen"] = float(np.nanmedian(sp))
        res[key] = r0
    out[m] = res
json.dump(out, open(F + "results/" + os.environ.get("OUTJSON", "stageF_modelfit.json"), "w"), indent=1)
for m, v in out.items():
    if m == "observed_stageE": continue
    s = v["shared"]; L = s.get("LIT", {})
    def f(n): return "%s %.2f [%s]" % (n, L[n]["gap"], ",".join("%.2f" % c if c is not None else "na" for c in L[n]["ci95"])) if n in L else n + " na"
    print(m, v["reps"], "units", s["units"], "zero-rep %.2f" % s.get("frac_reps_zero_units", 1), f("all"), f("old_high"), f("old_low"), f("conf_high"), "truth:", (lambda t: "%.2f" % t["LIT"]["all"]["gap"] if "LIT" in t else "na")(v["truth"]))
