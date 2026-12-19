# Compare simulated CSFS (Vindija-like derived allele, 100 YRI chromosomes) with observed YRI_proj50 CSFS.
# UNTESTED HYPOTHESIS work. Usage: python analyze.py [min_reps] [aa_error]
import numpy as np, glob, os, json, sys, csv
from scipy import stats
H = os.path.dirname(os.path.abspath(__file__))
MINREP = int(sys.argv[1]) if len(sys.argv) > 1 else 10
E = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
k = np.arange(1, 100); x = k / 100
MID = (x >= .2) & (x <= .8); HI = x > .8; LO = x < .2
obs = np.zeros(99); obs_se = np.zeros(99)
for row in csv.DictReader(open(os.path.join(H, "..", "reproduce", "csfs_bins.csv"))):
    if row["pop"] == "YRI_proj50":
        obs[int(row["k"]) - 1] = float(row["count_subset"]); obs_se[int(row["k"]) - 1] = float(row["jackknife_se"])
KMIN = int(os.environ.get("KMIN", 1))      # optional: drop bins k < KMIN (sensitivity to the low-frequency end)
KEEP = k >= KMIN
obs_full = obs.copy(); obs = obs[KEEP]; obs_se = obs_se[KEEP]
N_OBS = obs.sum(); p_obs = obs / N_OBS
NB = int(KEEP.sum())
def hm(c):
    c = c if len(c) == 99 else np.r_[np.full(99 - len(c), np.nan), c]
    return np.nanmean(c[HI]) / np.nanmean(c[MID])
def lm(c):
    c = c if len(c) == 99 else np.r_[np.full(99 - len(c), np.nan), c]
    return np.nanmean(c[LO]) / np.nanmean(c[MID])
def csfs(T, e=E):
    kk = np.arange(1, 100)
    w = 0.5 * T[kk, 1] + T[kk, 2]
    if e > 0:
        wf = 0.5 * T[100 - kk, 1] + T[100 - kk, 0]
        w = (1 - e) * w + e * wf
    return w.astype(float)
# observed-noise m_eff from the block jackknife (proportion scale, delta approx ignoring normalisation)
var_jk = (obs_se / N_OBS) ** 2
def fit(model):
    fs = sorted(glob.glob(os.path.join(H, "reps", model, "rep*.npy")))
    fs = [f for f in fs if not f.endswith(".tmp.npy")]
    if len(fs) < MINREP: return None
    C = np.array([csfs(np.load(f)) for f in fs])           # reps x 99
    C = C[:, KEEP]
    P = C / C.sum(1, keepdims=True)
    s = C.sum(0) / C.sum()
    ll = float((obs * np.log(s)).sum())
    # m_eff from replicate scatter (each replicate = 80 Mb, same size as our data); leave-one-out mean
    R = len(P); tot = C.sum(0)
    d2 = []
    for i in range(R):
        s_loo = (tot - C[i]) / (tot - C[i]).sum()
        d2.append(((P[i] - s_loo) ** 2 / (s_loo * (1 - s_loo))).sum())
    d2 = np.array(d2)
    m_eff_sim = NB / d2.mean()
    m_eff_jk = float(np.mean(s * (1 - s) / var_jk))
    m_eff = min(m_eff_sim, m_eff_jk)
    r = (p_obs - s) / np.sqrt(s * (1 - s) / m_eff)
    ks = stats.kstest(r, "norm")
    D_obs = float((r ** 2).sum())
    D_sim = d2 * m_eff                                    # same statistic for each sim replicate vs its LOO mean
    p_boot = float((np.sum(D_sim >= D_obs) + 1) / (R + 1))
    hms = np.array([hm(c) for c in C]); lms = np.array([lm(c) for c in C])
    asc_mb = C.sum(1).mean() / 80.0; mid_mb = np.array([np.nanmean(np.r_[np.full(99 - C.shape[1], np.nan), c][MID]) for c in C]).mean() / 80.0
    return dict(model=model, reps=R, loglik=ll, m_eff_sim=round(m_eff_sim, 1), m_eff_jk=round(m_eff_jk, 1),
                m_eff_used=round(m_eff, 1), KS_D=round(float(ks.statistic), 4), KS_p=float(ks.pvalue),
                chi2_like=round(D_obs, 1), chi2_df=NB, p_boot=p_boot, mean_resid=round(float(r.mean()), 3),
                hi_mid_mean=round(float(hms.mean()), 3), hi_mid_lo95=round(float(np.percentile(hms, 2.5)), 3), hi_mid_hi95=round(float(np.percentile(hms, 97.5)), 3),
                lo_mid_mean=round(float(lms.mean()), 3), hi_mid_pooled=round(hm(s), 3), lo_mid_pooled=round(lm(s), 3),
                asc_per_Mb=round(float(asc_mb), 1), mid_per_Mb=round(float(mid_mb), 3), s=s.tolist())
if __name__ == "__main__":
    tag = sys.argv[3] if len(sys.argv) > 3 else "screen"
    res = [f for f in (fit(m) for m in sorted(os.listdir(os.path.join(H, "reps")))) if f]
    res.sort(key=lambda d: -d["loglik"])
    best = res[0]["loglik"]
    os.makedirs(os.path.join(H, "results"), exist_ok=True)
    with open(os.path.join(H, "results", "fit_%s_e%g_kmin%d.csv" % (tag, E, KMIN)), "w", newline="") as fh:
        keys = [kk for kk in res[0] if kk != "s"] + ["dLL_vs_best"]
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader()
        for d in res: w.writerow({**{kk: d[kk] for kk in keys if kk != "dLL_vs_best"}, "dLL_vs_best": round(d["loglik"] - best, 1)})
    json.dump({d["model"]: d["s"] for d in res}, open(os.path.join(H, "results", "sim_props_%s_e%g_kmin%d.json" % (tag, E, KMIN)), "w"))
    print("KMIN", KMIN, "observed hi/mid %.3f lo/mid %.3f  mid/Mb %.3f  N_obs %.0f" % (hm(obs_full), lm(obs_full), obs_full[MID].mean() / 79.75, N_OBS))
    for d in res[:int(sys.argv[4]) if len(sys.argv) > 4 else 15]:
        print("%-28s n=%3d dLL=%9.1f KSp=%.2g pboot=%.3f chi2=%7.1f meff=%5.0f hi/mid=%.3f [%.3f,%.3f] lo/mid=%.3f mid/Mb=%.2f" % (
            d["model"], d["reps"], d["loglik"] - best, d["KS_p"], d["p_boot"], d["chi2_like"], d["m_eff_used"], d["hi_mid_mean"], d["hi_mid_lo95"], d["hi_mid_hi95"], d["lo_mid_mean"], d["mid_per_Mb"]))
