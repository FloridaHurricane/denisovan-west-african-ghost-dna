# Stage D part 2 analysis: excess in TRACE-proxy "called shared" tracts vs matched controls, E0 and LIT error.
import numpy as np, glob, os, json, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageD")
D = "/workspace/ghost-dna/followup/stageD/"
k = np.arange(101); x = k / 100; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def amat(d):
    q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
def err(T, e1, e2): T = T @ amat(e2); return (1 - e1) * T + e1 * T[::-1, ::-1] if e1 > 0 else T
def cs(T): return 0.5 * T[..., 1] + T[..., 2]
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
VARS = ["truth", "span", "span100kb", "span_rec70", "span_lowt", "ev"]
out = {}
for d in sorted(glob.glob(D + "scratch/reps/*")):
    m = os.path.basename(d); fs = [f for f in sorted(glob.glob(d + "/rep*.npz")) if "tmp" not in f]
    if len(fs) < 5: continue
    R = [dict(np.load(f)) for f in fs]; nrep = len(R); out[m] = {"reps": nrep}
    for v in VARS:
        for sc, e1, e2 in (("E0", 0, 0), ("LIT", 0.01, 0.006)):
            row = {}
            for st in ("any", "f2", "f5", "f10"):
                ins = np.array([cs(err(r["%s__%s__in" % (v, st)], e1, e2)) for r in R])
                bp = np.array([float(r["%s__%s__bp" % (v, st)]) for r in R])
                rr = {"shared_frac": float(bp.mean() / 80e6), "excess_in": float(exc(ins.sum(0)))}
                if st in ("any", "f5"):
                    cm = np.array([cs(err(r["%s__%s__ctrl_matched" % (v, st)], e1, e2)) for r in R])
                    cl = np.array([cs(err(r["%s__%s__ctrl_len" % (v, st)], e1, e2)) for r in R])
                    al = np.array([cs(err(r["all"], e1, e2)) for r in R]); ou = al - ins
                    rr.update(excess_ctrl_matched=float(exc(cm.sum(0))), excess_ctrl_len=float(exc(cl.sum(0))), excess_outside=float(exc(ou.sum(0))))
                    rr["diff_matched"] = rr["excess_in"] - rr["excess_ctrl_matched"]; rr["diff_len"] = rr["excess_in"] - rr["excess_ctrl_len"]
                    rng = np.random.default_rng(1); bd = []
                    for _ in range(500):
                        ii = rng.integers(0, nrep, nrep); bd.append(exc(ins[ii].sum(0)) - exc(cm[ii].sum(0)))
                    bd = np.array(bd); bd = bd[np.isfinite(bd)]
                    rr["diff_matched_ci"] = [float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))] if len(bd) > 50 else [np.nan, np.nan]
                    rr["p_diff_le_obs"] = float((bd <= -0.21).mean()) if len(bd) else np.nan
                    covS = np.array([r["%s__%s__covS" % (v, st)] for r in R]); ca = np.array([r["cov_all"] for r in R])
                    rr["covS_over_all"] = (covS.mean(0) / ca.mean(0)).tolist()
                row[st] = rr
            out[m].setdefault(v, {})[sc] = row
json.dump(out, open(D + "results/stageD_sim.json", "w"), indent=1, default=float)
for m in out:
    for v in VARS:
        L = out[m][v]["LIT"]; a = L["any"]
        print("%-26s %-10s frac %.4f in %.2f ctrlM %.2f diff %+.2f [%+.2f,%+.2f] p<=-0.21 %.3f | strata in any/f2/f5/f10 %s | covS/all %s" % (
            m, v, a["shared_frac"], a["excess_in"], a.get("excess_ctrl_matched", np.nan), a.get("diff_matched", np.nan), *a.get("diff_matched_ci", [np.nan, np.nan]),
            a.get("p_diff_le_obs", np.nan), "/".join("%.2f" % L[s]["excess_in"] for s in ("any", "f2", "f5", "f10")), np.round(a.get("covS_over_all", [0, 0]), 2)))

# f5 stratum contrast
for m in out:
    for v in ("truth", "span", "span_rec70"):
        f5 = out[m][v]["LIT"]["f5"]
        if "diff_matched" in f5: print("f5 %-26s %-10s in %.2f ctrl %.2f diff %+.2f CI %s" % (m, v, f5["excess_in"], f5["excess_ctrl_matched"], f5["diff_matched"], np.round(f5["diff_matched_ci"], 2)))
# Mixture rule-out: called shared bp = (1-pi) true all-human-ghost calls (A model, span proxy) + pi false-positive-like calls (N_base, span proxy)
def pooled(m, v, key, e1, e2):
    fs = [f for f in sorted(glob.glob(D + "scratch/reps/%s/rep*.npz" % m)) if "tmp" not in f]
    T = sum(np.load(f)["%s__any__%s" % (v, key)] for f in fs); bp = sum(float(np.load(f)["%s__any__bp" % v]) for f in fs)
    return cs(err(T, e1, e2)), bp
mix = {}
for Am in ("A_T830_f0.01", "A_T830_f0.01_adm120"):
    for Fm in ("N_base", "Y_T625_f0.01"):
        iA, bA = pooled(Am, "span", "in", .01, .006); cA, _ = pooled(Am, "span", "ctrl_matched", .01, .006)
        iN, bN = pooled(Fm, "span", "in", .01, .006); cN, _ = pooled(Fm, "span", "ctrl_matched", .01, .006)
        row = []
        for pi in np.round(np.arange(0, 1.0001, 0.05), 2):
            ii = (1 - pi) * iA / bA + pi * iN / bN; cc = (1 - pi) * cA / bA + pi * cN / bN
            row.append([float(pi), float(exc(ii) - exc(cc)), float(exc(ii))])
        mix[Am + "+" + Fm] = row
        cross = [r[0] for r in row if r[1] <= -0.21]
        print("mix %s: diff at pi=0 %+.2f, 0.5 %+.2f, 0.8 %+.2f; first pi with diff<=-0.21: %s" % (Am + "+" + Fm, row[0][1], row[10][1], row[16][1], cross[0] if cross else "none"))
json.dump(mix, open(D + "results/stageD_mixture.json", "w"), indent=1)
