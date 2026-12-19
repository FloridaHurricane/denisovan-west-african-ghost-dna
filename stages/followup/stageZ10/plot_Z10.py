#!/usr/bin/env python3
"""Plot Stage Z10 closing checks on chr10 block D.
Plain-English labels, untested-hypothesis framing, zero odds/probability scores.
"""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Z10 = "/workspace/ghost-dna/stageZ10/results/"
OUT = "/workspace/ghost-dna/followup/plots/stageZ10_closing_checks.png"

c1 = json.load(open(Z10 + "check1_sv_inv.json"))
c2 = json.load(open(Z10 + "check2_divergence_clock.json"))
c3 = json.load(open(Z10 + "check3_recomb_selection.json"))

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.2), dpi=180)
fig.patch.set_facecolor("white")

# ---- Panel A: Check 1 - Flipped or Copied DNA? ----
ax = axes[0, 0]
categories = [
    "Inversions in 5 SV\ncatalogs (±100 kb)",
    "Copied segments\n(SegDups) inside D",
    "Same-strand pairs\nat D edges (homD)",
    "Pairs spanning\n15–50 kb (homD)",
    "Edge-linking split\nreads (homD)",
]
vals = [0, 0, 0, 0, 0]
y = np.arange(len(categories))
ax.barh(y, vals, color="#2b6cb0", height=0.55)
for i, v in enumerate(vals):
    ax.text(0.15, i, "0  (none found)", va="center", ha="left", fontweight="bold", color="#1a365d", fontsize=9.5)
ax.set_yticks(y)
ax.set_yticklabels(categories, fontsize=9)
ax.invert_yaxis()
ax.set_xlim(0, 5)
ax.set_xticks([])
ax.spines["bottom"].set_visible(False)
ax.set_title("A. Check 1: Flipped or copied DNA? — Ruled out", loc="left", pad=8)

# Summary box inside Panel A
box_txt = (
    "Additional 30x read checks (Stage X + Z10):\n"
    "• Read depth ratio (D vs flanks): 0.996 vs 1.000 (p = 0.48)\n"
    "• D-letter purity at 83 markers (homD): 99.99%\n"
    "• Unique mappability: 99.97% (hg19), 99.57% (hg38)\n"
    "• Nearest copied segment (SegDup): 126.6 kb away"
)
ax.text(0.98, 0.50, box_txt, transform=ax.transAxes, fontsize=8.2,
        va="center", ha="right", bbox=dict(boxstyle="round,pad=0.45", facecolor="#edf2f7", edgecolor="#cbd5e0"))

# ---- Panel B: Check 2a - Fast-changing DNA? (Human-Chimp divergence) ----
ax = axes[0, 1]
flanks = c2["flanks_20"]
offsets = [f["offset_idx"] * 34.26 for f in flanks]
dhc_flanks = [f["d_hc"] * 100.0 for f in flanks]
# Insert block D at offset 0
all_x = offsets[:10] + [0.0] + offsets[10:]
all_y = dhc_flanks[:10] + [c2["block_D"]["full_34kb"]["d_hc"] * 100.0] + dhc_flanks[10:]

colors_b = ["#a0aec0"] * 10 + ["#c53030"] + ["#a0aec0"] * 10
ax.bar(all_x, all_y, width=28, color=colors_b, edgecolor="none", zorder=3)
ax.axhline(1.23, color="#2d3748", linestyle="--", linewidth=1.2, label="Genome average (1.23%)", zorder=4)
ax.axhline(c2["chr10_random_summary"]["d_hc_median"] * 100, color="#3182ce", linestyle=":", linewidth=1.4,
           label=f"Chr10 random median ({c2['chr10_random_summary']['d_hc_median']*100:.2f}%)", zorder=4)
ax.annotate("Block D: 0.974%\n(21% slower than avg;\n10th pct on chr10)",
            xy=(0, 0.974), xytext=(-260, 1.72),
            arrowprops=dict(arrowstyle="->", color="#c53030", lw=1.3),
            fontsize=8.6, fontweight="bold", color="#9b2c2c",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff5f5", edgecolor="#feb2b2"))
ax.set_xlabel("Distance from Block D (kb, 34.3-kb windows)")
ax.set_ylabel("Human–Chimp DNA difference (%)")
ax.set_ylim(0, 2.25)
ax.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white")
ax.set_title("B. Check 2a: Fast-changing DNA? — Ruled out", loc="left", pad=8)

# ---- Panel C: Check 2b - Ancestral split & local-speed age check ----
ax = axes[1, 0]
# Show local-speed-adjusted ages (millions of years)
age_labels = [
    "D vs Ordinary\n(local-speed pedigree)",
    "D vs Ordinary\n(unadjusted pedigree)",
    "D vs Ordinary\n(chimp-ratio, 10 Ma)",
    "D vs Ordinary\n(strict 6.5 Ma floor)",
    "D vs Altai Denisovan\n(core, local-speed)",
    "Ordinary vs Neanderthal\n(local-speed pedigree)",
    "Within African D\n(local-speed pedigree)",
]
# Compute exact values from Check 2 & Z6
# Local-speed pedigree = uncal / (0.9739 / 1.23) for full, or uncal / (1.0353 / 1.23) for core
hc_ratio_full = c2["block_D"]["full_34kb"]["d_hc"] / 0.0123  # 0.7918
hc_ratio_core = c2["block_D"]["sub_15_34kb_core"]["d_hc"] / 0.0123  # 0.8417
full_p = c2["scaled_ages"]["full_34kb"]["pairs"]
core_p = c2["scaled_ages"]["core_19kb"]["pairs"]

age_vals = [
    (full_p["OrdA_D"]["uncal_ka_mu0p5e9"] / hc_ratio_full) / 1000.0,  # 4.19 Ma
    full_p["OrdA_D"]["uncal_ka_mu0p5e9"] / 1000.0,                     # 3.32 Ma
    (full_p["OrdA_D"]["d_per10kb"] / 10000.0 / c2["block_D"]["full_34kb"]["d_hc"]) * 10.0,  # 3.41 Ma
    full_p["OrdA_D"]["cal_HC_6p5Ma_ka"] / 1000.0,                      # 2.21 Ma
    (core_p["D_Den"]["uncal_ka_mu0p5e9"] / hc_ratio_core) / 1000.0,    # 1.30 Ma
    (full_p["OrdA_Vin"]["uncal_ka_mu0p5e9"] / hc_ratio_full) / 1000.0, # 1.40 Ma
    (full_p["D_D"]["uncal_ka_mu0p5e9"] / hc_ratio_full) / 1000.0,      # 0.26 Ma
]
bar_cols = ["#c53030", "#dd6b20", "#ed8936", "#ecc94b", "#3182ce", "#718096", "#38a169"]
y2 = np.arange(len(age_labels))
ax.barh(y2, age_vals, color=bar_cols, height=0.62)
for i, v in enumerate(age_vals):
    ax.text(v + 0.08, i, f"{v:.2f} Ma", va="center", ha="left", fontsize=8.8, fontweight="bold")
ax.set_yticks(y2)
ax.set_yticklabels(age_labels, fontsize=8.5)
ax.invert_yaxis()
ax.set_xlim(0, 5.2)
ax.set_xlabel("Estimated DNA split age (millions of years ago)")
ax.set_title("C. Check 2b: Age stays old & 83 markers split 42 vs 38", loc="left", pad=8)
ax.text(0.98, 0.04, "Chimp + Gorilla consensus\nat 83 D-tagging markers:\n• 42 where D is older\n• 38 where Ordinary is older\n(3 ambiguous) → two sister branches",
        transform=ax.transAxes, fontsize=8.1, va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7fafc", edgecolor="#cbd5e0"))

# ---- Panel D: Check 3 - Shuffling rate (HapMap II) & Tajima's D ----
ax = axes[1, 1]
prof = c3["chr10_recomb_profile_25kb"]
px = [(r["start_hg19"] + r["end_hg19"]) / 2.0 / 1e6 for r in prof]
py = [r["rate_cM_per_Mb"] for r in prof]

ax.fill_between(px, py, color="#bee3f8", alpha=0.55)
ax.plot(px, py, color="#2b6cb0", linewidth=1.6, label="Local shuffling rate (25-kb bins)")
ax.axvspan(66.424408, 66.458668, color="#fed7d7", alpha=0.75, zorder=2, label="Block D (0.33 cM/Mb)")
ax.axhline(c3["hapmap_GRCh37"]["genome_mean_cM_per_Mb"], color="#2d3748", linestyle="--", linewidth=1.1,
           label=f"Genome mean ({c3['hapmap_GRCh37']['genome_mean_cM_per_Mb']:.2f} cM/Mb)")
ax.axhline(c3["hapmap_GRCh37"]["genome_median_cM_per_Mb"], color="#718096", linestyle=":", linewidth=1.2,
           label=f"Genome median ({c3['hapmap_GRCh37']['genome_median_cM_per_Mb']:.2f} cM/Mb)")

ax.annotate("Block D: 0.33 cM/Mb\n(36th pct chr10,\n40th pct genome-wide)",
            xy=(66.441, 0.33), xytext=(66.58, 2.75),
            arrowprops=dict(arrowstyle="->", color="#c53030", lw=1.3),
            fontsize=8.4, fontweight="bold", color="#9b2c2c",
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor="#feb2b2"))

sel_txt = (
    "Selection check (1000G + Stage W):\n"
    "• YRI Tajima's D = -0.44 (73rd pct)\n"
    "• AFR Tajima's D = -0.92 (87th pct)\n"
    "• BetaScan top-1% hits: 0 / 26 pops"
)
ax.text(0.98, 0.96, sel_txt, transform=ax.transAxes, fontsize=8.0, va="top", ha="right",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7fafc", edgecolor="#cbd5e0"))

ax.set_xlabel("Chromosome 10 position (Mb, hg19)")
ax.set_ylabel("Shuffling rate (cM / Mb, HapMap II)")
ax.set_ylim(0, max(py) * 1.18)
ax.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white")
ax.set_title("D. Check 3: Mildly low shuffling, sharp right-edge hotspot", loc="left", pad=8)

fig.suptitle(
    "Stage Z10 Closing Checks on Chr10 Block D (34.3 kb, 10q21.2) — UNTESTED HYPOTHESIS",
    fontsize=13, fontweight="bold", y=0.985
)
fig.text(
    0.5, 0.008,
    "Open data only: UCSC (hg19/hg38), gnomAD-SV, dbVar, DGV, 1000G Phase 3 & NYGC 30x CRAMs, Ensembl EPO primates, HapMap II GRCh37. Mainstream framing; no probability scores.",
    ha="center", fontsize=8.0, color="#4a5568"
)

plt.tight_layout(rect=[0, 0.025, 1, 0.955], h_pad=2.2, w_pad=2.0)
plt.savefig(OUT, dpi=180)
print(f"Saved {OUT}")
