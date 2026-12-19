# Stage A plots. UNTESTED HYPOTHESIS work.
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, csv, os
H = "/workspace/ghost-dna/followup"
# ---- Step 0 plot: observed CSFS vs best ghost / structure / no-ghost under E0 and LIT
P = json.load(open(H + "/results/step0_props_final.json")); S = json.load(open(H + "/results/step0_summary_final.json"))
obs = np.zeros(99)
for row in csv.DictReader(open(H + "/../reproduce/csfs_bins.csv")):
    if row["pop"] == "YRI_proj50": obs[int(row["k"]) - 1] = float(row["count_subset"])
po = obs / obs.sum(); x = np.arange(1, 100) / 100
fig, ax = plt.subplots(1, 3, figsize=(17, 5), sharey=True)
for a, sc, title in zip(ax, ["E0", "LIT", "DS15_allele"], ["No error (checkpoint 3)", "Published error estimates (1% / 0.6%)", "D&S 'needed' errors (15% / 3%)"]):
    a.plot(x, po / po[(x >= .2) & (x <= .8)].mean(), "k.", label="YRI observed (1000G)")
    sc_s = S["scenarios"][sc]
    for fam, col in [("ghost", "tab:red"), ("struct", "tab:blue"), ("base", "tab:green")]:
        m = sc_s["ghost_best"]["model"] if fam == "ghost" else sc_s["gaps"][fam]["model"]
        s = np.array(P[sc + "|" + m]); a.plot(x, s / s[(x >= .2) & (x <= .8)].mean(), color=col, lw=1.6, label=m)
    a.set_title(title); a.set_xlabel("derived-allele frequency in YRI (Vindija-derived sites)"); a.set_ylim(0, 6); a.legend(fontsize=7)
ax[0].set_ylabel("count / mean of 20-80% bins")
fig.suptitle("Stage A step 0 - UNTESTED HYPOTHESIS: CSFS fits with ancestral-allele and archaic-genotype error (simplified msprime models)", fontsize=10)
fig.tight_layout(); fig.savefig(H + "/plots/step0_csfs_error_fits.png", dpi=130)
# ---- Step 2 plot: tract-length excess by population + calibration
O = json.load(open(H + "/step2/results/step2_observed.json")); C = json.load(open(H + "/step2/results/step2_calibration.json"))
W = json.load(open(H + "/step2/results/step2_withinYRI_calibration.json"))
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
pops = ["YRI", "LWK", "EUR", "EAS", "SAS", "OCN"]; cols = ["#b5651d", "#d2a060", "#4a7ab5", "#4a9a5a", "#9a5ab5", "#888888"]
v = [O["per_pop"][p + "|Ghost"]["excess_kb"] for p in pops]; ci = [O["per_pop"][p + "|Ghost"]["excess_ci_kb"] for p in pops]
ax[0].bar(pops, v, color=cols, yerr=[[a - c[0] for a, c in zip(v, ci)], [c[1] - a for a, c in zip(v, ci)]])
ax[0].set_ylabel("mean ghost tract length above 50 kb (kb)"); ax[0].set_title("TRACE ghost tracts: observed")
L = np.load(H + "/step2/results/step2_lengths.npz")
for p, c in zip(pops, cols):
    d = L[p + "_Ghost"]; xs = np.sort(d); ax[1].semilogy(xs / 1e3, 1 - np.arange(len(xs)) / len(xs), color=c, label=p)
ax[1].set_xlim(50, 400); ax[1].set_xlabel("tract length (kb)"); ax[1].set_ylabel("fraction of tracts longer"); ax[1].legend(); ax[1].set_title("Length tails (log scale)")
labs = ["obs YRI/non-Afr", "sim single 80ka", "sim single 120ka", "sim single 200ka", "sim 120ka + WA 43ka 0.5%", "sim 120ka + WA 43ka 1%", "sim 120ka + WA 80ka 1%"]
vals = [O["ratio_YRI_vs_nonAfr"]["ratio"], C["single_80ka_f1"]["50"]["ratio_YRI_nonAfr"], C["single_120ka_f1"]["50"]["ratio_YRI_nonAfr"], C["single_200ka_f1"]["50"]["ratio_YRI_nonAfr"],
        C["single120+WA43_f0.5"]["50"]["ratio_YRI_nonAfr"], C["single120+WA43_f1"]["50"]["ratio_YRI_nonAfr"], C["single120+WA80_f1"]["50"]["ratio_YRI_nonAfr"]]
labs += ["obs within-YRI: YRI-only/shared", "sim single 120ka (within-YRI)", "sim +WA 43ka 0.5% (within-YRI)"]
vals += [O["YRIonly_vs_shared_within_YRI"]["ratio"], W["single_120ka_f1"]["ratio"], W["single120+WA43_f0.5"]["ratio"]]
cc = ["k"] + ["tab:blue"] * 3 + ["tab:red"] * 2 + ["tab:orange"] + ["k", "tab:blue", "tab:red"]
ax[2].barh(range(len(vals)), vals, color=cc); ax[2].set_yticks(range(len(vals))); ax[2].set_yticklabels(labs, fontsize=8); ax[2].axvline(1, color="gray", ls=":")
ax[2].invert_yaxis(); ax[2].set_xlabel("tract-length ratio (excess above 50 kb)"); ax[2].set_title("Observed vs simulated (true tracts, no caller model)")
fig.suptitle("Stage A step 2 - UNTESTED HYPOTHESIS: TRACE ghost tract lengths (Zhang et al. 2026) vs single-pulse and extra-West-African-pulse simulations", fontsize=10)
fig.tight_layout(); fig.savefig(H + "/plots/step2_tract_lengths.png", dpi=130)
print("ok")
