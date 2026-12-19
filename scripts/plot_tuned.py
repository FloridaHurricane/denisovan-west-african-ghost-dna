#!/usr/bin/env python3
"""Figure: tuned Path 1 confirmation. UNTESTED HYPOTHESIS WORK."""
import json, sys
sys.dont_write_bytecode = True
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = "/workspace/ghost-dna/catalog/path1_gc_showdown/"
D = json.load(open(OUT + "tuned_path1_summary.json"))
R = D["tuned_runs"]; P2 = D["path2_full_gc"]
t100 = R["tuned_fullgc_100bp"]; t300 = R["tuned_fullgc_300bp"]
def g(r, k): return r["per_genome"][k], r["per_genome_se"][k]

labels = ["Real 1000G\nAfrican catalog", "Tuned Path 1\nFull GC, 100 bp\n(n=120)", "Tuned Path 1\nFull GC, 300 bp\n(n=120)", "Path 2 Ragsdale\n2023, Full GC", "Path 2 Cousins\n2025, Full GC"]
den = [12, g(t100, "ge_den")[0], g(t300, "ge_den")[0], P2["ragsdale_gcfull"]["ge_den"], P2["cousins_gcfull"]["ge_den"]]
den_se = [0, g(t100, "ge_den")[1], g(t300, "ge_den")[1], P2["ragsdale_gcfull"]["ge_den_se"], P2["cousins_gcfull"]["ge_den_se"]]
f10 = [8, g(t100, "ge_den_f1015")[0], g(t300, "ge_den_f1015")[0], P2["ragsdale_gcfull"]["ge_den_f1015"], P2["cousins_gcfull"]["ge_den_f1015"]]
f10_se = [0, g(t100, "ge_den_f1015")[1], g(t300, "ge_den_f1015")[1], P2["ragsdale_gcfull"]["ge_den_f1015_se"], P2["cousins_gcfull"]["ge_den_f1015_se"]]
cols = ["#b2182b", "#1b7837", "#66a61e", "#d95f02", "#7570b3"]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 6.2), dpi=200, gridspec_kw={"width_ratios": [1.35, 1]})
x = np.arange(len(labels)); w = 0.38
b1 = ax1.bar(x - w/2, den, w, yerr=den_se, color=cols, capsize=4, label="Ultra-deep Denisovan-looking (>=34.15)")
b2 = ax1.bar(x + w/2, f10, w, yerr=f10_se, color=cols, alpha=0.45, hatch="//", capsize=4, label="Same, at 10-15% African frequency")
for xi, v, se in zip(x - w/2, den, den_se):
    ax1.text(xi, v + se + 0.6, f"{v:.1f}" if v not in (12,) else "12", ha="center", fontsize=9, fontweight="bold")
for xi, v, se in zip(x + w/2, f10, f10_se):
    ax1.text(xi, v + se + 0.6, f"{v:.1f}" if v != 8 else "8", ha="center", fontsize=9)
ax1.set_xticks(x); ax1.set_xticklabels(labels, fontsize=8.8)
ax1.set_ylabel("Stretches per genome (2.8 Gb, stratum-reweighted)")
ax1.set_ylim(0, max(d + s for d, s in zip(den, den_se)) * 1.25)
ax1.set_title("A. Ultra-deep Denisovan-looking stretch counts", fontweight="bold")
ax1.legend(loc="upper right", fontsize=8.8, frameon=False)
ax1.grid(axis="y", linestyle=":", alpha=0.4)

# Panel B lengths
groups = [
    ("Real 34\nDenisovan-looking\n(median 59.8 kb)", None, "#b2182b"),
    ("Tuned Path 1\n100 bp\n(n=%d)" % t100["tracts_den_looking_ge34.15"]["n_clusters"], t100["tracts_den_looking_ge34.15"].get("lengths_kb", []), "#1b7837"),
    ("Tuned Path 1\n300 bp\n(n=%d)" % t300["tracts_den_looking_ge34.15"]["n_clusters"], t300["tracts_den_looking_ge34.15"].get("lengths_kb", []), "#66a61e"),
    ("Tuned Path 1\n100 bp, all types\n(n=%d)" % t100["tracts_all_types_ge34.15"]["n_clusters"], t100["tracts_all_types_ge34.15"]["lengths_kb"], "#4d9221"),
]
# real distribution
import csv
real_L = []
try:
    for row in csv.DictReader(open("/workspace/ghost-dna/catalog/traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t"):
        if row.get("length_kb"): real_L.append(float(row["length_kb"]))
except Exception as ex:
    print("real lengths unavailable", ex)
positions = []; 
rng = np.random.default_rng(3)
data_sets = [real_L] + [gg[1] for gg in groups[1:]]
names = [groups[0][0]] + [gg[1-1+1][0] for gg in []]
names = [gg[0] for gg in groups]
colors = [gg[2] for gg in groups]
for i, (vals, c) in enumerate(zip(data_sets, colors)):
    if not vals: continue
    vals = np.array(vals)
    ax2.scatter(np.full(len(vals), i) + rng.uniform(-0.13, 0.13, len(vals)), vals, s=26, color=c, alpha=0.75, zorder=3)
    med = np.median(vals)
    ax2.plot([i - 0.28, i + 0.28], [med, med], color="black", lw=2.2, zorder=4)
    ax2.text(i, max(vals) + 8, "median\n%.0f kb" % med, ha="center", va="bottom", fontsize=8.5)
ax2.axhline(59.8, color="#b2182b", ls="--", lw=1.3, zorder=1)
ax2.set_xticks(range(len(names))); ax2.set_xticklabels(names, fontsize=8.6)
ax2.set_ylabel("Unbroken tract length (kb)")
ax2.set_ylim(0, 400)
ax2.set_title("B. Unbroken tract lengths (black bar = median)", fontweight="bold", pad=12)
ax2.grid(axis="y", linestyle=":", alpha=0.4)
fig.suptitle("Tuned Path 1 confirmation under full short-patch DNA-copying (5.9e-8)\nGhost 2.75 Ma, 1.5% into Africans at 250 ka, 5% into Denisovans at 350 ka  |  Untested hypothesis",
             fontsize=12, fontweight="bold")
fig.text(0.5, 0.005, "Path 2 under full DNA-copying produced 0.22 (Ragsdale) and 0.00 (Cousins) ultra-deep Denisovan-looking stretches per genome, too few to measure lengths.",
         ha="center", fontsize=8.8)
plt.tight_layout(rect=[0, 0.035, 1, 0.92])
plt.savefig(OUT + "path1_tuned_confirmation.png", dpi=200)
print("real n", len(real_L), "median", np.median(real_L) if real_L else None)
print("saved")
