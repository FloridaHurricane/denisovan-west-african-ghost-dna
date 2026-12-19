import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import json

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
cat = json.load(open(Z5 + "results/hits_catalog.json"))
hits = [h for h in cat if h["stratum"] != "CTRL"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 6.0), gridspec_kw={"width_ratios": [1.35, 1.0]})
fig.patch.set_facecolor("white")

# --- Panel A: Observed Genome-Wide Count vs Stage Z2 Predictions ---
labels = [
    "Observed (Exact Z2 test,\n0% non-African)",
    "Observed (Exact Z2 test,\n<=0.5% non-African)",
    "Observed (Relaxed <=5/10kb,\ndivergent, <=0.5% OOA)",
    "Observed (Polymorphic-only\nchr10-like, 0% OOA)",
    "Pure Luck prediction\n(Stage Z2 middle model)",
    "1% Mixing 250k yrs ago\n(Stage Z2 simulation)",
    "1% Mixing 150k yrs ago\n(Stage Z2 simulation)",
    "1% Mixing 50k yrs ago\n(Stage Z2 simulation)",
]
vals = [0.0, 18.9, 20.9, 23.9, 18.5, 203.0, 401.0, 797.0]
errs = [0.0, 18.4, 18.4, 18.4, 1.5, 27.0, 67.0, 150.0]
colors = ["#1b6ca8", "#1b6ca8", "#3a86c8", "#6aa8dc", "#2a9d8f", "#e76f51", "#d9534f", "#b52b27"]

y = np.arange(len(labels))[::-1]
ax1.barh(y, vals, color=colors, edgecolor="#222222", linewidth=0.7, height=0.62, zorder=3)
xerr_lo = [min(v, e) for v, e in zip(vals, errs)]
ax1.errorbar(vals, y, xerr=[xerr_lo, errs], fmt="none", ecolor="#222222", elinewidth=1.2, capsize=3, zorder=4)

ax1.axvspan(5, 30, color="#2a9d8f", alpha=0.14, zorder=1, label="Pure-luck range (5-30)")
ax1.axvline(18.5, color="#2a9d8f", linestyle="--", linewidth=1.1, zorder=2)

for yi, v, e in zip(y, vals, errs):
    if v == 0:
        txt = "0 (exact)"
        xp = 12
    elif v < 100:
        txt = f"{v:.1f} (+/- {e:.1f})" if e >= 1 else f"{v:.1f}"
        xp = v + e + 14
    else:
        txt = f"{v:.0f} (+/- {e:.0f})"
        xp = v + e + 16
    ax1.text(xp, yi, txt, va="center", ha="left", fontsize=9.1, fontweight="bold", color="#222222")

ax1.set_yticks(y)
ax1.set_yticklabels(labels, fontsize=9.1)
ax1.set_xlim(0, 1120)
ax1.set_xlabel("Expected stretches across the whole human genome (22 autosomes)", fontsize=9.8, fontweight="bold")
ax1.set_title("A. Real Genome vs. Luck vs. 1% Ancient Mixing", fontsize=11.5, fontweight="bold", pad=10)
ax1.grid(axis="x", linestyle=":", alpha=0.5, zorder=0)
ax1.legend(loc="upper right", frameon=True, fontsize=8.8)
ax1.spines["top"].set_visible(False)
ax1.spines["right"].set_visible(False)

# --- Panel B: What are the 12 surviving hits? ---
plot_hits = [h for h in hits if h["A_p10_afr"] < 25]
ax2.plot([0, 17], [0, 17], color="#777777", linestyle="--", linewidth=1.1, zorder=1)
ax2.fill_between([0, 17], [2, 19], [19, 19], color="#457b9d", alpha=0.07, zorder=0)

for h in plot_hits:
    c = "#1b6ca8" if h["arch_class"] == "Den-closer" else "#e9a825"
    mk = "s" if h["segdup"] else "o"
    ax2.scatter(h["A_p10_afr"], h["vin_A_p10"], s=80, color=c, marker=mk, edgecolor="#222222", linewidth=0.9, zorder=4)

handles = [
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#e9a825", markeredgecolor="#222", markersize=8, label="Equally close to Nea & Den (10/12)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="#1b6ca8", markeredgecolor="#222", markersize=8, label="Closer to Denisovan (2/12)"),
    Line2D([0], [0], marker="s", color="w", markerfacecolor="#999999", markeredgecolor="#222", markersize=8, label="Overlaps DNA copy-trap (2/12)"),
    Line2D([0], [0], color="#777777", linestyle="--", linewidth=1.1, label="Equal distance line"),
]
ax2.legend(handles=handles, loc="lower right", fontsize=8.3, frameon=True)

med_rec = np.median([h["recomb_cM_Mb"] for h in hits if h["recomb_cM_Mb"] >= 0])
n_low = sum(1 for h in hits if 0 <= h["recomb_cM_Mb"] < 1.2)
box_txt = (
    f"Surviving hits (n=12; 1 outlier off-scale)\n"
    f"• 10/12 match Neanderthal just as well\n"
    f"• Median DNA shuffling: {med_rec:.2f} cM/Mb\n"
    f"  ({n_low}/12 slower than genome avg 1.2)"
)
ax2.text(0.04, 0.96, box_txt, transform=ax2.transAxes, va="top", ha="left", fontsize=8.6,
         bbox=dict(boxstyle="round,pad=0.4", facecolor="#f8f9fa", edgecolor="#cccccc"))

ax2.set_xlim(0, 13.5)
ax2.set_ylim(0, 17.5)
ax2.set_xlabel("Differences from Altai Denisovan (per 10,000 letters)", fontsize=9.8, fontweight="bold")
ax2.set_ylabel("Differences from Vindija Neanderthal (per 10,000 letters)", fontsize=9.8, fontweight="bold")
ax2.set_title("B. Are the Surviving Hits Denisovan-Only?", fontsize=11.5, fontweight="bold", pad=10)
ax2.grid(linestyle=":", alpha=0.5, zorder=0)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)

fig.suptitle("Stage Z5: Whole-Genome Count of African-Only Denisovan-Like Stretches (Untested Hypothesis)",
             fontsize=13, fontweight="bold", y=0.98)
fig.text(0.5, 0.01,
         "Data: 1000 Genomes Phase 3 (77.8M SNVs, 22 autosomes; 1,322 AFR & 2,992 non-AFR haplotypes) + MPI-EVA Altai Denisovan & Vindija Neanderthal. Pure-luck & mixing bars from Stage Z2.",
         ha="center", fontsize=8.3, color="#555555")

plt.tight_layout(rect=[0, 0.035, 1, 0.94])
out_fn = "/workspace/ghost-dna/followup/plots/stageZ5_genomewide_count.png"
plt.savefig(out_fn, dpi=180)
print("Saved", out_fn)
