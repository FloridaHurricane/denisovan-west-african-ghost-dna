# Stage A, Step 0: re-fit checkpoint-3 models with ancestral-allele misidentification and archaic genotype error.
# UNTESTED HYPOTHESIS work. Re-uses kept per-replicate joint tables T[k,a] (k = derived count in 100 YRI chromosomes,
# a = derived count in 2 Vindija-like chromosomes) from ../../simulate/reps/. Errors are applied analytically to the tables,
# which is exact in expectation because the tables keep every (k, a) cell including a = 0 and k = 0/100.
# Error values are LOCKED (not tuned):
#   DS15: eps = 0.15 ancestral misidentification, delta = 0.03 archaic genotyping error (D&S 2020 main text: the error
#         rates a NO-GHOST model needed to fit; D&S judged them far above published estimates).
#   LIT:  eps = 0.01 (EPO ancestral-sequence error) and delta = 0.006 (Vindija modern-human contamination), the
#         published estimates D&S quote as realistic.
#   E0:   no error (checkpoint 3 as run).
# Two archaic-error implementations (D&S supplement S1.1 could not be read: PDF fetches returned 403):
#   allele: each of the 2 archaic alleles flips independently with prob delta;
#   geno:   with prob delta the archaic genotype is replaced by one of the other two genotypes, uniformly.
import numpy as np, glob, os, json, csv, sys
H = os.path.dirname(os.path.abspath(__file__))
REPS = os.environ.get("REPS", os.path.join(H, "..", "simulate", "reps"))
TAG = os.environ.get("TAG", "")
OBSF = os.path.join(H, "..", "reproduce", "csfs_bins.csv")
k = np.arange(1, 100); x = k / 100
MID = (x >= .2) & (x <= .8); HI = x > .8; LO = x < .2
obs = np.zeros(99); obs_se = np.zeros(99)
for row in csv.DictReader(open(OBSF)):
    if row["pop"] == "YRI_proj50":
        obs[int(row["k"]) - 1] = float(row["count_subset"]); obs_se[int(row["k"]) - 1] = float(row["jackknife_se"])
N_OBS = obs.sum(); p_obs = obs / N_OBS
var_jk = (obs_se / N_OBS) ** 2
def hm(c): return np.mean(c[HI]) / np.mean(c[MID])
def lm(c): return np.mean(c[LO]) / np.mean(c[MID])
def arch_matrix(delta, kind):
    M = np.eye(3)
    if delta <= 0: return M
    if kind == "allele":
        d = delta; q = 1 - d
        M = np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])  # row = true a, col = called a
    else:
        M = np.full((3, 3), delta / 2); np.fill_diagonal(M, 1 - delta)
    return M
def apply_err(T, eps, delta, kind):
    T = T.astype(float) @ arch_matrix(delta, kind)       # archaic genotype error
    if eps > 0:
        T = (1 - eps) * T + eps * T[::-1, ::-1]            # polarity flip: k -> 100-k, a -> 2-a
    return T
def csfs(T):
    return 0.5 * T[k, 1] + T[k, 2]
def load(model):
    fs = sorted(f for f in glob.glob(os.path.join(REPS, model, "rep*.npy")) if not f.endswith(".tmp.npy"))
    return np.array([np.load(f) for f in fs])
def fit(TT, eps, delta, kind, rng, nboot=200):
    C = np.array([csfs(apply_err(T, eps, delta, kind)) for T in TT])
    P = C / C.sum(1, keepdims=True); tot = C.sum(0); s = tot / tot.sum()
    ll = float((obs * np.log(s)).sum())
    R = len(C)
    d2 = np.array([(((P[i] - (tot - C[i]) / (tot - C[i]).sum()) ** 2) / (s * (1 - s))).sum() for i in range(R)])
    m_eff = min(99 / d2.mean(), float(np.mean(s * (1 - s) / var_jk)))
    D_obs = float((((p_obs - s) ** 2) / (s * (1 - s) / m_eff)).sum())
    p_boot = float((np.sum(d2 * m_eff >= D_obs) + 1) / (R + 1))
    hms = np.array([hm(c) for c in C])
    bidx = rng.integers(0, R, (nboot, R))
    llb = np.array([float((obs * np.log(C[b].sum(0) / C[b].sum())).sum()) for b in bidx])
    return dict(reps=R, loglik=ll, chi2_like=round(D_obs, 1), p_boot=round(p_boot, 4), hi_mid=round(float(hms.mean()), 3),
                hi_lo95=round(float(np.percentile(hms, 2.5)), 3), hi_hi95=round(float(np.percentile(hms, 97.5)), 3),
                lo_mid=round(float(lm(s)), 3), llb=llb, s=s)
SCEN = [("E0", 0.0, 0.0, "allele"), ("LIT", 0.01, 0.006, "allele"), ("DS15_allele", 0.15, 0.03, "allele"), ("DS15_geno", 0.15, 0.03, "geno")]
if __name__ == "__main__":
    out = os.path.join(H, "results"); os.makedirs(out, exist_ok=True)
    models = sorted(os.listdir(REPS))
    data = {m: load(m) for m in models}
    rows = []; props = {}; boots = {}
    for sc, eps, delta, kind in SCEN:
        rng = np.random.default_rng(7)
        for m in models:
            if len(data[m]) < int(os.environ.get("MINREP", 10)): continue
            r = fit(data[m], eps, delta, kind, rng)
            fam = m.split("_")[0]
            boots[(sc, m)] = r.pop("llb"); props[sc + "|" + m] = r.pop("s").tolist()
            rows.append(dict(scenario=sc, eps=eps, delta=delta, kind=kind, model=m, family=fam, **r))
        print("done", sc, flush=True)
    # per scenario: rank, dLL vs best, and bootstrap CI on gaps between family bests (front-runners have 200 reps)
    summ = {}
    for sc, *_ in SCEN:
        R = sorted([r for r in rows if r["scenario"] == sc], key=lambda r: -r["loglik"])
        best = R[0]["loglik"]
        for r in R: r["dLL_vs_best"] = round(r["loglik"] - best, 1)
        fb = {}
        for fam in ["ghost", "struct", "base"]:
            c = [r for r in R if r["family"] == fam]
            fb[fam] = c[0] if c else None
        g = fb["ghost"]; gaps = {}
        for fam in ["struct", "base"]:
            o = fb[fam]
            d = boots[(sc, g["model"])] - boots[(sc, o["model"])]
            gaps[fam] = dict(model=o["model"], reps=o["reps"], dLL=round(o["loglik"] - g["loglik"], 1),
                             ci95=[round(float(np.percentile(-d, 2.5)), 1), round(float(np.percentile(-d, 97.5)), 1)],
                             hi_mid=o["hi_mid"], p_boot=o["p_boot"], chi2=o["chi2_like"])
        summ[sc] = dict(best_overall=R[0]["model"], ghost_best=dict(model=g["model"], reps=g["reps"], hi_mid=g["hi_mid"],
                        hi_range=[g["hi_lo95"], g["hi_hi95"]], p_boot=g["p_boot"], chi2=g["chi2_like"]), gaps=gaps,
                        top10=[(r["model"], r["reps"], r["dLL_vs_best"], r["hi_mid"], r["p_boot"]) for r in R[:10]])
    with open(os.path.join(out, "step0_fits%s.csv" % TAG), "w", newline="") as fh:
        keys = list(rows[0].keys()); w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    json.dump(props, open(os.path.join(out, "step0_props%s.json" % TAG), "w"))
    json.dump(dict(observed_hi_mid=round(hm(obs), 3), observed_lo_mid=round(lm(obs), 3), scenarios=summ),
              open(os.path.join(out, "step0_summary%s.json" % TAG), "w"), indent=1)
    print(json.dumps(dict(observed_hi_mid=round(hm(obs), 3), scenarios=summ), indent=1))
