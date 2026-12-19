#!/usr/bin/env python3
"""Plot Stage Z11: Empirical-map simulations, expanded admixture grid, basal ghost contrast, and matched Table 2 benchmarks."""
import glob
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES_DIR = "/workspace/ghost-dna/stageZ11/results"
OUT_PNG = "/workspace/ghost-dna/followup/plots/stageZ11_reviewer_sims.png"

data = {}
for fn in sorted(glob.glob(os.path.join(RES_DIR, "*.json"))):
    if fn.endswith("stageZ11_summary.json"):
        continue
    d = json.load(open(fn))
    data[d["name"]] = d

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
})

fig, axes = plt.subplots(2, 2, figsize=(14.8, 10.4), dpi=180)
fig.patch.set_facecolor("white")

# Panel A: Empirical vs Uniform Map & Chr10 Local Map
ax = axes[0, 0]
items_a = [
    ("Unif 1.0\n(ILS)", "UNIF_ILS_1.00", "#8da0cb"),
    ("Unif 0.52\n(ILS, Z2)", "UNIF_ILS_0.52", "#66c2a5"),
    ("Emp Map\n(ILS)", "EMP_ILS_base", "#2b8cbe"),
    ("Chr10 D\nMap (ILS)", "EMP_ILS_chr10D", "#045a8d"),
    ("Emp Map\nmu=1.5e-8", "EMP_ILS_mu1.5e-8", "#74a9cf"),
    ("1% DEN\n250 ka", "EMP_MIX_DEN_f0.01_t250ka", "#fc8d59"),
    ("1% DEN\n150 ka", "EMP_MIX_DEN_f0.01_t150ka", "#e34a33"),
    ("1% DEN\n100 ka", "EMP_MIX_DEN_f0.01_t100ka", "#d7301f"),
    ("1% DEN\n50 ka", "EMP_MIX_DEN_f0.01_t50ka", "#990000"),
    ("1% DEN-sis\n150 ka", "EMP_MIX_DENSIS_f0.01_t150ka", "#b35806"),
]
x = np.arange(len(items_a))
vals = [data[k]["expected_tracts_2p8Gb"]["A_3.0_ooa0"] for _, k, _ in items_a]
errs = [data[k]["expected_tracts_se"]["A_3.0_ooa0"] for _, k, _ in items_a]
cols = [c for _, _, c in items_a]

ax.bar(x, vals, yerr=errs, capsize=3, color=cols, edgecolor="#222222", linewidth=0.6, alpha=0.92)
ax.axhline(145.1, color="#b2182b", linestyle="--", linewidth=1.3, label="Observed k=0: chr22 95% UB (145)")
ax.axhline(14.5, color="#1b7837", linestyle=":", linewidth=1.5, label="Observed k=0: sim-weighted 95% UB (14.5)")
ax.set_yscale("log")
ax.set_ylim(1, 2600)
ax.set_xticks(x)
ax.set_xticklabels([lbl for lbl, _, _ in items_a], fontsize=7.6)
ax.set_ylabel("Expected stretches per 2.8 Gb (log scale)")
ax.set_title("A. Empirical HapMap II Map vs. Uniform Map (Metric A ≤3.0/10 kb, 0% OOA)")
ax.grid(axis="y", alpha=0.25)
for xi, v, e in zip(x, vals, errs):
    ax.text(xi, (v + e) * 1.13, f"{v:.0f}" if v >= 10 else f"{v:.1f}",
            ha="center", va="bottom", fontsize=7.8, fontweight="bold")
ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92)

# Panel B: Expanded Denisovan-Related Admixture Grid
ax = axes[0, 1]
pulses = [0.0005, 0.001, 0.0025, 0.005, 0.01]
px = np.arange(len(pulses))
plabels = ["0.05%", "0.1%", "0.25%", "0.5%", "1.0%"]
times_cfg = [
    (100, "#d7301f", "o", "100 ka (50–150 ka)"),
    (250, "#fc8d59", "s", "250 ka"),
    (400, "#fe9929", "^", "400 ka"),
    (600, "#8c510a", "D", "600 ka (ND stem)"),
]
ils_m = data["EMP_ILS_base"]["expected_tracts_2p8Gb"]["A_3.0_ooa0"]
ils_se = data["EMP_ILS_base"]["expected_tracts_se"]["A_3.0_ooa0"]
ax.axhspan(ils_m - 1.96 * ils_se, ils_m + 1.96 * ils_se, color="#2b8cbe", alpha=0.18, label=f"Empirical ILS 95% CI ({ils_m:.1f}±{ils_se:.1f})")
ax.axhline(ils_m, color="#2b8cbe", linestyle="-", linewidth=1.1)
ax.axhline(145.1, color="#b2182b", linestyle="--", linewidth=1.3, label="chr22 k=0 95% UB (145)")

for tp, col, mk, lbl in times_cfg:
    ys = [data[f"EMP_MIX_DEN_f{f}_t{tp}ka"]["expected_tracts_2p8Gb"]["A_3.0_ooa0"] for f in pulses]
    es = [data[f"EMP_MIX_DEN_f{f}_t{tp}ka"]["expected_tracts_se"]["A_3.0_ooa0"] for f in pulses]
    ax.errorbar(px, ys, yerr=es, marker=mk, color=col, linewidth=1.8, markersize=6, capsize=3, label=lbl)

ax.set_yscale("log")
ax.set_ylim(20, 1800)
ax.set_xticks(px)
ax.set_xticklabels(plabels)
ax.set_xlabel("Denisovan-related admixture pulse size into Africa")
ax.set_ylabel("Expected stretches per 2.8 Gb (log scale)")
ax.set_title("B. Expanded Denisovan-Lineage Pulse Grid (Empirical Map)")
ax.grid(True, alpha=0.25)
ax.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)

# Panel C: Non-Denisovan Deep Basal Ghost Donor
ax = axes[1, 0]
ax.axhspan(ils_m - 1.96 * ils_se, ils_m + 1.96 * ils_se, color="#2b8cbe", alpha=0.18, label=f"Empirical ILS 95% CI ({ils_m:.1f}±{ils_se:.1f})")
ax.axhline(ils_m, color="#2b8cbe", linestyle="-", linewidth=1.1)
ax.axhline(145.1, color="#b2182b", linestyle="--", linewidth=1.3, label="chr22 k=0 95% UB (145)")

basal_cfg = [
    (100, "#756bb1", "o", "Basal ghost 100 ka"),
    (250, "#54278f", "s", "Basal ghost 250 ka"),
    (400, "#9e9ac8", "^", "Basal ghost 400 ka"),
    (600, "#3f007d", "D", "Basal ghost 600 ka"),
]
for tp, col, mk, lbl in basal_cfg:
    ys = [data[f"EMP_MIX_BASAL_f{f}_t{tp}ka"]["expected_tracts_2p8Gb"]["A_3.0_ooa0"] for f in pulses]
    es = [data[f"EMP_MIX_BASAL_f{f}_t{tp}ka"]["expected_tracts_se"]["A_3.0_ooa0"] for f in pulses]
    ax.errorbar(px, ys, yerr=es, marker=mk, color=col, linewidth=1.6, markersize=5.5, capsize=3, label=lbl)

ax.set_yscale("log")
ax.set_ylim(20, 1800)
ax.set_xticks(px)
ax.set_xticklabels(plabels)
ax.set_xlabel("Deep basal ghost (1.2 Ma split) pulse size into Africa")
ax.set_ylabel("Expected Denisovan-matching stretches / 2.8 Gb")
ax.set_title("C. Non-Denisovan Deep Basal Ghost Produces No Excess Denisovan Matches")
ax.grid(True, alpha=0.25)
ax.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)
ax.text(0.5, 0.56, "All 20 basal-ghost scenarios stay flat inside the neutral ILS band (35–89)\n→ Census cannot rule out a non-Denisovan ghost, and a basal ghost\ncannot explain why chr10 block D specifically matches Denisovan.",
        transform=ax.transAxes, ha="center", va="center", fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#f7f4f9", edgecolor="#756bb1", alpha=0.92))

# Panel D: Matched Table 2 Benchmarks
ax = axes[1, 1]
crit_labels = [
    "Metric A\n≤2.2, 0% OOA",
    "Metric A\n≤3.0, 0% OOA",
    "Metric A\n≤3.0, ≤0.5%",
    "Metric A (div)\n≤5.0, ≤0.5%",
    "Metric B (poly)\n≤3.0, chr10-like",
]
crit_keys = ["A_2.2_ooa0", "A_3.0_ooa0", "A_3.0_ooa05", "A_5.0_ooa05_div10", "B_3.0_ooa0_chr10"]
obs_vals = [0.55, 0.55, 18.9, 20.9, 23.9]
obs_note = ["0\n(UB≤145)", "0\n(UB≤145)", "18.9", "20.9", "23.9"]

ils_vals = [data["EMP_ILS_base"]["expected_tracts_2p8Gb"][k] for k in crit_keys]
ils15_vals = [max(data["EMP_ILS_mu1.5e-8"]["expected_tracts_2p8Gb"][k], 0.55) for k in crit_keys]
mix150_vals = [data["EMP_MIX_DEN_f0.01_t150ka"]["expected_tracts_2p8Gb"][k] for k in crit_keys]

xc = np.arange(len(crit_keys))
w = 0.20
ax.bar(xc - 1.5*w, obs_vals, width=w, color="#1b7837", edgecolor="#222", linewidth=0.6, label="Observed (Stage Z5)")
ax.bar(xc - 0.5*w, ils15_vals, width=w, color="#74a9cf", edgecolor="#222", linewidth=0.6, label="Emp ILS (mu=1.5e-8, chr22-cal)")
ax.bar(xc + 0.5*w, ils_vals, width=w, color="#2b8cbe", edgecolor="#222", linewidth=0.6, label="Emp ILS (mu=1.25e-8, base)")
ax.bar(xc + 1.5*w, mix150_vals, width=w, color="#d7301f", edgecolor="#222", linewidth=0.6, label="Emp 1% DEN @ 150 ka")

for i, (ov, nt) in enumerate(zip(obs_vals, obs_note)):
    ax.text(xc[i] - 1.5*w, ov * 1.25, nt, ha="center", va="bottom", fontsize=7.0, color="#1b7837", fontweight="bold")

ax.set_yscale("log")
ax.set_ylim(0.3, 3500)
ax.set_xticks(xc)
ax.set_xticklabels(crit_labels, fontsize=8.0)
ax.set_ylabel("Expected / Observed stretches per 2.8 Gb")
ax.set_title("D. Matched Table 2 Benchmarks Across Strict, Relaxed & Metric B Cutoffs")
ax.grid(axis="y", alpha=0.25)
ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.5)

fig.suptitle("Stage Z11: Empirical Recombination Map Simulations, Expanded Admixture Grid & Matched Table 2 Benchmarks (Untested Hypothesis)",
             fontsize=12.0, fontweight="bold", y=0.985)
fig.text(0.5, 0.008,
         "HapMap II GRCh37 genetic map (512 autosomal 5-Mb blocks + chr10 D local map), msprime 1.4.5, 49 scenarios (23.8 Gb simulated). Everything shown is an exploratory, untested hypothesis.",
         ha="center", fontsize=8.3, color="#444444", style="italic")

plt.tight_layout(rect=[0, 0.025, 1, 0.96])
plt.savefig(OUT_PNG, dpi=180)
print("Saved", OUT_PNG)
