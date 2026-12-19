# Observed vs simulated CSFS shapes (UNTESTED HYPOTHESIS). Reads results/sim_props_final_e0_kmin1.json
import json, os, csv, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(H, "results", "sim_props_final_e0_kmin1.json")))
obs = np.zeros(99); se = np.zeros(99)
for r in csv.DictReader(open(os.path.join(H, "..", "reproduce", "csfs_bins.csv"))):
    if r["pop"] == "YRI_proj50": obs[int(r["k"])-1] = float(r["count_subset"]); se[int(r["k"])-1] = float(r["jackknife_se"])
k = np.arange(1, 100)
show = [("base_Na18500", "No ghost: Gravel 2011 + archaic baseline", "tab:gray"),
        ("struct_T300_m0.0001_Na10000", "No ghost: deep African structure (best tested)", "tab:blue"),
        ("ghost_T625_f0.11_Na18500", "Ghost model C at D&S posterior means (f=0.11)", "tab:red"),
        ("ghost_T360_f0.01_Na18500", "Ghost model C, best in our grid (f=0.01, split 360 ka)", "tab:green")]
fig, ax = plt.subplots(figsize=(10, 6))
m = obs.mean()
ax.fill_between(k, (obs - 1.96*se)/m, (obs + 1.96*se)/m, color="k", alpha=.15, label="Observed YRI 95% band (block jackknife)")
ax.plot(k, obs/m, "k.", ms=4, label="Observed YRI (Vindija-derived, projected to 50 people)")
for key, lab, c in show:
    if key in S:
        s = np.array(S[key]); ax.plot(k, s/s.mean(), color=c, lw=2, label=lab)
ax.axhline(1, ls=":", color="k", lw=.8); ax.axvspan(80.5, 99.5, color="orange", alpha=.08)
ax.text(90, ax.get_ylim()[1]*0.93 if False else 3.2, "high-frequency\nbins (>80%)", ha="center", fontsize=9)
ax.set_ylim(0, 3.6 if (obs/m).max() < 3.6 else None)
ax.set_xlabel("Derived allele count among 100 YRI chromosomes"); ax.set_ylabel("Count / mean count (flat line = simple no-gene-flow expectation)")
ax.set_title("CSFS shape: observed vs simulated (UNTESTED HYPOTHESIS; checkpoint 3, simplified D&S 2020 models)")
ax.legend(fontsize=8, loc="upper center"); fig.tight_layout()
fig.savefig(os.path.join(H, "csfs_models_vs_observed.png"), dpi=130); print("saved")
