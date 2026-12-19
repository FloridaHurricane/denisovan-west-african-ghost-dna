#!/usr/bin/env python3
"""Stage Z12 3-panel publication figure (polished layout). UNTESTED HYPOTHESIS WORK."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = "/workspace/ghost-dna/stageZ12/results/"
OUT_PNG = "/workspace/ghost-dna/followup/plots/stageZ12_flanks_assemblies.png"

p1 = json.load(open(RES + "part1_me_flanks.json"))
p2 = json.load(open(RES + "part2_assemblies.json"))

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, axes = plt.subplots(1, 3, figsize=(16.8, 5.4), dpi=180)
fig.patch.set_facecolor("white")

# ---------------- PANEL A: Middle Eastern Flanks (+-500 kb) ----------------
ax = axes[0]
wins = p1["window_profile_25kb"]
x_kb = np.array([w["mid_kb"] for w in wins])
me_d = np.array([w["menaD_nn10_afr_mean"] for w in wins])
me_c = np.array([w["mena_nonD_nn10_afr_mean"] for w in wins])
af_d = np.array([w["afrD_nn10_afr_mean"] for w in wins])

ax.axvspan(-17.1, 17.1, color="#ffe8cc", alpha=0.85, zorder=0, label="Block D (34.3 kb)")
ax.axvspan(20, 75, color="#e9d8fd", alpha=0.55, zorder=0, label="Right flank hotspot (2.08 cM/Mb)")
ax.plot(x_kb, af_d, color="#2b6cb0", lw=1.5, alpha=0.85, label="African D carriers (n=200)")
ax.plot(x_kb, me_d, color="#c53030", lw=2.2, marker="o", ms=3.0, label="Middle Eastern D (n=11)")
ax.plot(x_kb, me_c, color="#718096", lw=1.5, ls="--", label="Middle Eastern non-D ctrl (n=100)")

ax.axhline(0.5, color="#cbd5e0", lw=0.9, ls=":")
ax.set_xlim(-505, 505)
ax.set_ylim(-0.02, 1.15)
ax.set_xlabel("Distance from Block D edge (kb, GRCh38)")
ax.set_ylabel("African share of 10 nearest haplotypes")
ax.set_title("A. Middle Eastern D Flanks (±500 kb)")
ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#e2e8f0", fontsize=7.6)

ax.text(
    -490, 1.12,
    "Immediate flanks: L1=87%, R1=98% AFR (vs 14–19% ctrl)\nMean AFR run: 219 kb / 0.35 cM (7 lineages: 248 kb / 0.37 cM)",
    fontsize=7.6, va="top", ha="left",
    bbox=dict(boxstyle="round,pad=0.3", facecolor="#fffaf0", edgecolor="#dd6b20", lw=0.8)
)

# ---------------- PANEL B: Complete-Assembly Colinearity & SV Check ----------------
ax = axes[1]
dp = p2["dotplot"]
fx = np.array(dp["fwd_x"]) / 1e3
fy = np.array(dp["fwd_y"]) / 1e3

ax.axvspan(20.0, 54.26, color="#ffe8cc", alpha=0.55, zorder=0)
ax.axhspan(20.0, 54.26, color="#ffe8cc", alpha=0.55, zorder=0)
ax.plot([0, 74.26], [0, 74.26], color="#cbd5e0", lw=1.0, ls="--", zorder=1)
ax.scatter(fx, fy, s=5, color="#2b6cb0", alpha=0.9, zorder=2, label=f"Forward 31-mer matches ({dp['n_fwd_hits']:,})")
ax.scatter([], [], s=14, color="#c53030", label=f"Reverse-comp matches ({dp['n_rev_hits']})")

ax.set_xlim(0, 75)
ax.set_ylim(0, 75)
ax.set_xlabel("GRCh38 chr10:64.645–64.719 Mb (kb)")
ax.set_ylabel("NA19240#1 (YRI D assembly) (kb)")
ax.set_title("B. Long-Read Assembly Check (±20 kb)")
ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#e2e8f0", fontsize=7.8)

ax.text(37.1, 2.2, "Block D (34.3 kb)", ha="center", va="bottom", fontsize=7.8, color="#9c4221", fontweight="bold")
ax.text(
    73.5, 6.0,
    "HPRC v2.1: 19/464 D haps (3 hom.)\nHGSVC3 v1.0: 5/130 D haps\n(23 unique D assemblies)\n• Inversions ('<' nodes/SV): 0\n• D-specific SVs ≥50 bp / MEI: 0\n• Missing bubbles in D: 0.00\n• Block D len: 34,244–34,251 bp\n  (GRCh38: 34,261 bp; max Δ 35 bp)",
    fontsize=7.5, va="bottom", ha="right",
    bbox=dict(boxstyle="round,pad=0.35", facecolor="#f0fff4", edgecolor="#2f855a", lw=0.8)
)

# ---------------- PANEL C: Huerta-Sanchez 2014 Analytical ILS Test ----------------
ax = axes[2]
ages_ma = np.linspace(0.20, 5.2, 300)
L_obs = 34260.0
gen_yr = 29.0

def gam2_surv(age_ma_arr, r_cm_mb, branches=1):
    r = r_cm_mb * 1e-8
    t_gen = (age_ma_arr * 1e6) / gen_yr
    x = r * (branches * t_gen) * L_obs
    return (1.0 + x) * np.exp(-x)

y_local_1b = gam2_surv(ages_ma, 0.332, 1)
y_local_2b = gam2_surv(ages_ma, 0.332, 2)
y_gavg_1b  = gam2_surv(ages_ma, 1.000, 1)

ax.axvspan(0.55, 0.765, color="#ebf8ff", alpha=0.9, zorder=0, label="Human–Denisovan split (550–765 ka)")
ax.axvspan(4.2, 4.8, color="#fff5f5", alpha=0.9, zorder=0, label="D vs ordinary split (4.2–4.8 Ma)")

ax.semilogy(ages_ma, y_local_1b, color="#2b6cb0", lw=2.3, label="r = 0.332 cM/Mb (1-branch, Gamma-2)")
ax.semilogy(ages_ma, y_local_2b, color="#3182ce", lw=1.7, ls="--", label="r = 0.332 cM/Mb (2-branch, Gamma-2)")
ax.semilogy(ages_ma, y_gavg_1b,  color="#a0aec0", lw=1.4, ls=":", label="r = 1.00 cM/Mb (genome avg, 1-branch)")

ax.scatter([0.65, 4.5], [gam2_surv(0.65, 0.332, 1), gam2_surv(4.5, 0.332, 1)], color="#2b6cb0", s=34, zorder=4)
ax.scatter([0.65, 4.5], [gam2_surv(0.65, 0.332, 2), gam2_surv(4.5, 0.332, 2)], color="#3182ce", s=28, zorder=4)

ax.annotate("20–37% (1b)\n1.7–7.1% (2b)", xy=(0.72, 0.25), xytext=(1.35, 0.14),
            fontsize=7.6, color="#2b6cb0", fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="#2b6cb0", lw=0.9))
ax.annotate("1.3e-7 to 1.2e-6 (1b)\n(single-site unbroken)", xy=(4.5, 4.0e-7), xytext=(2.55, 2.5e-4),
            fontsize=7.5, color="#c53030", fontweight="bold",
            arrowprops=dict(arrowstyle="->", color="#c53030", lw=0.9))

ax.set_xlim(0.2, 5.1)
ax.set_ylim(1e-16, 2.0)
ax.set_xlabel("Divergence time t (Ma, 29 yr/gen)")
ax.set_ylabel("Survival prob. P(tract ≥ 34.3 kb)")
ax.set_title("C. Analytical ILS Test (Huerta-Sánchez 2014)")
ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.94, edgecolor="#e2e8f0", fontsize=7.3)

ax.text(
    4.98, 2.5e-11,
    "Z11 empirical-map ILS sims:\n54–57 D-like ≥30 kb tracts/genome\n(7.0 at μ=1.5e-8); coldspots +\n84k-window tail + 650 ka tree\nreconcile single-site 4.5 Ma rate.",
    fontsize=7.3, va="center", ha="right",
    bbox=dict(boxstyle="round,pad=0.3", facecolor="#f7fafc", edgecolor="#718096", lw=0.8)
)

fig.suptitle(
    "Stage Z12: Middle Eastern Flanks, Long-Read Assemblies & Analytical ILS Tract Test on chr10 Block D  [UNTESTED HYPOTHESIS]",
    fontsize=12.2, fontweight="bold", y=0.99
)
fig.tight_layout(rect=[0, 0.01, 1, 0.94])
fig.savefig(OUT_PNG, dpi=180)
print("Saved polished", OUT_PNG)
