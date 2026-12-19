# Stage F2 mixture: genuine all-human-ghost shared calls (C or C2 reps) + structure/ILS-driven false shared calls (N_base reps),
# mixed at a fixed total shared fraction of 0.9% with false-call share pi. UNTESTED-HYPOTHESIS WORK.
import numpy as np, glob, json, os
F = "/workspace/ghost-dna/followup/stageF/"
k = np.arange(101); x = k / 100; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def amat(d): q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
def err(T, e1, e2): T = T @ amat(e2); return (1 - e1) * T + e1 * T[..., ::-1, ::-1] if e1 > 0 else T
def cs(T): return 0.5 * T[..., 1] + T[..., 2]
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
def load(m):
    R = [dict(np.load(f)) for f in sorted(glob.glob(F + "scratch/reps/%s/rep*.npz" % m)) if "tmp" not in f]
    Si = np.array([cs(err(r["shared_Tin"], .01, .006)).sum(0) if len(r["shared_bp"]) else np.zeros(101) for r in R])
    Sc = np.array([cs(err(r["shared_Tc"], .01, .006)).sum(0) if len(r["shared_bp"]) else np.zeros(101) for r in R])
    bp = np.array([r["shared_bp"].sum() for r in R]); return Si, Sc, bp, len(R)
N = load("N_base"); out = {"target_shared_frac": 0.009, "N_base_shared_frac": float(N[2].sum() / (N[3] * 80e6))}
rng = np.random.default_rng(3); NBOOT = 1000
for gm in ("C_A830_f0.01", "C2_A830_f0.005"):
    Cm = load(gm); fC = Cm[2].sum() / (Cm[3] * 80e6); res = {"ghost_model_shared_frac": float(fC), "curve": []}
    bC = [rng.integers(0, Cm[3], Cm[3]) for _ in range(NBOOT)]; bN = [rng.integers(0, N[3], N[3]) for _ in range(NBOOT)]
    def mix(pi, ic, iN):
        # per-bp spectra of each source, weighted by share of the 0.9% shared set
        ci, cc, cb = Cm[0][ic].sum(0), Cm[1][ic].sum(0), Cm[2][ic].sum(); ni, nc, nb = N[0][iN].sum(0), N[1][iN].sum(0), N[2][iN].sum()
        Ti = (1 - pi) * ci / cb + pi * ni / nb; Tc = (1 - pi) * cc / cb + pi * nc / nb; return exc(Ti) - exc(Tc)
    allC, allN = np.arange(Cm[3]), np.arange(N[3])
    for pi in np.round(np.arange(0, 1.0001, 0.05), 2):
        g = mix(pi, allC, allN); bb = np.array([mix(pi, a, b) for a, b in zip(bC, bN)]); bb = bb[np.isfinite(bb)]
        res["curve"].append(dict(pi=float(pi), gap=float(g), ci=[float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))],
                                 genuine_shared_frac=float((1 - pi) * 0.009), false_shared_frac=float(pi * 0.009), false_rate_vs_N_base=float(pi * 0.009 / out["N_base_shared_frac"]),
                                 ghost_scale_vs_model=float((1 - pi) * 0.009 / fC)))
    cv = res["curve"]; neg = [c for c in cv if c["ci"][1] < 0]; obs = [c for c in cv if c["ci"][0] <= -0.24 <= c["ci"][1]]
    res["min_pi_gap_CI_below_0"] = neg[0]["pi"] if neg else None; res["pi_range_consistent_with_-0.24"] = [obs[0]["pi"], obs[-1]["pi"]] if obs else None
    out[gm] = res
json.dump(out, open(F + "results/stageF2_mixture.json", "w"), indent=1)
for gm in ("C_A830_f0.01", "C2_A830_f0.005"):
    r = out[gm]; print(gm, "frac %.4f" % r["ghost_model_shared_frac"], "min pi CI<0:", r["min_pi_gap_CI_below_0"], "pi consistent w -0.24:", r["pi_range_consistent_with_-0.24"])
    for c in r["curve"][::2]: print("  pi %.2f gap %.2f [%.2f, %.2f] false x%.0f N_base rate" % (c["pi"], c["gap"], c["ci"][0], c["ci"][1], c["false_rate_vs_N_base"]))
