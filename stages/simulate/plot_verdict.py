# Verdict plot + bootstrap uncertainty (UNTESTED HYPOTHESIS work). Reads results/sim_props_final_e0_kmin1.json and fit_final csv.
import json, os, csv, glob, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import analyze as A
H = A.H
S = json.load(open(os.path.join(H, "results", "sim_props_final_e0_kmin1.json")))
best = {"No ghost (base)": "base_Na18500", "Deep structure": "struct_T300_m0.0001_Na10000", "Ghost": "ghost_T625_f0.01_Na18500"}
cols = {"No ghost (base)": "tab:gray", "Deep structure": "tab:blue", "Ghost": "tab:red"}
obs, se = A.obs_full, np.zeros(99)
for r in csv.DictReader(open(os.path.join(H, "..", "reproduce", "csfs_bins.csv"))):
    if r["pop"] == "YRI_proj50": se[int(r["k"])-1] = float(r["jackknife_se"])
k = np.arange(1, 100); m = obs.mean()
rng = np.random.default_rng(1); out = {}
for fam, mod in best.items():
    fs = sorted(f for f in glob.glob(os.path.join(H, "reps", mod, "rep*.npy")) if not f.endswith(".tmp.npy"))
    C = np.array([A.csfs(np.load(f)) for f in fs]); n = len(C)
    def ll(idx):
        s = C[idx].sum(0) / C[idx].sum(); return float((obs * np.log(s)).sum())
    bs = np.array([ll(rng.integers(0, n, n)) for _ in range(1000)])
    hm = np.array([A.hm(c) for c in C])
    out[fam] = dict(model=mod, reps=n, loglik=ll(np.arange(n)), ll_boot_lo=float(np.percentile(bs, 2.5)), ll_boot_hi=float(np.percentile(bs, 97.5)),
                    hi_mid_mean=float(hm.mean()), hi_mid_sd_per80Mb=float(hm.std(ddof=1)), bs=bs.tolist())
obs_hm = A.hm(obs); obs_hm_se = 0.06
for fam, d in out.items():
    d["z_hi_mid"] = (obs_hm - d["hi_mid_mean"]) / np.hypot(obs_hm_se, d["hi_mid_sd_per80Mb"])
g = np.array(out["Ghost"]["bs"])
for fam in ("No ghost (base)", "Deep structure"):
    dd = g - np.array(out[fam]["bs"]); out[fam]["dLL_ghost_minus_this_mean"] = float(dd.mean()); out[fam]["dLL_ghost_minus_this_ci95"] = [float(np.percentile(dd, 2.5)), float(np.percentile(dd, 97.5))]
for d in out.values(): d.pop("bs")
out["observed"] = dict(hi_mid=obs_hm, hi_mid_se=obs_hm_se)
json.dump(out, open(os.path.join(H, "results", "final_verdict_numbers.json"), "w"), indent=1)
fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.4]))
a1.fill_between(k, (obs-1.96*se)/m, (obs+1.96*se)/m, color="k", alpha=.15, label="Real YRI 95% band (block jackknife)")
a1.plot(k, obs/m, "k.", ms=4, label="Real YRI (Vindija-derived alleles, projected to 50 people)")
for fam, mod in best.items():
    s = np.array(S[mod]); a1.plot(k, s/s.mean(), color=cols[fam], lw=2, label="%s: best = %s (hi/mid %.2f)" % (fam, mod, out[fam]["hi_mid_mean"]))
    a2.plot(k, (obs/m - s/s.mean()), color=cols[fam], lw=1.2, label=fam)
a1.axvspan(80.5, 99.5, color="orange", alpha=.08); a1.axhline(1, ls=":", color="k", lw=.8); a1.set_ylim(0, 3.6)
a1.set_ylabel("Count / mean count"); a1.legend(fontsize=8, loc="upper center")
a1.set_title("Real YRI vs best model of each family  (UNTESTED HYPOTHESIS; checkpoint 3 verdict: ghost favored, qualified)\nreal high-frequency excess %.2f ± 0.06; ghost %.2f, structure %.2f, no-ghost %.2f" % (obs_hm, out["Ghost"]["hi_mid_mean"], out["Deep structure"]["hi_mid_mean"], out["No ghost (base)"]["hi_mid_mean"]), fontsize=9)
a2.axhline(0, color="k", lw=.8); a2.set_ylim(-1, 1); a2.set_ylabel("Real minus model"); a2.set_xlabel("Derived allele count among 100 YRI chromosomes"); a2.legend(fontsize=8, ncol=3)
fig.tight_layout(); fig.savefig(os.path.join(H, "results", "final_verdict.png"), dpi=130); print(json.dumps(out, indent=1))
