# Stage Z6 plain-English plot: Population B test at chr10 block D vs 39 random 34.3-kb African windows.
# UNTESTED HYPOTHESIS WORK.
import json, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Z6 = "/workspace/ghost-dna/followup/stageZ6/"
chr10 = json.load(open(Z6 + "results/chr10_popB.json"))
base = json.load(open(Z6 + "results/baseline_40.json"))

core = chr10["core_19kb_all3arch"]
full = chr10["full_34kb_all3arch"]

fig = plt.figure(figsize=(16.5, 7.2), dpi=160, facecolor="white")
gs = fig.add_gridspec(1, 3, width_ratios=[1.10, 1.30, 1.00], wspace=0.50, left=0.125, right=0.955, top=0.82, bottom=0.16)

# --- PANEL A: chr10 split times (clean 19.3-kb core, calibrated) ---
ax1 = fig.add_subplot(gs[0, 0])
pairs = [
    ("Ordinary Africa vs.\nVindija Neanderthal", core["ages_cal_ka"]["OrdA_Vin"]/1e3, "#2b8cbe"),
    ("Ordinary Africa vs.\nAltai Neanderthal",   core["ages_cal_ka"]["OrdA_Alt"]/1e3, "#2b8cbe"),
    ("African D vs.\nAltai Denisovan",           core["ages_cal_ka"]["D_Den"]/1e3,    "#e6550d"),
    ("Ordinary Africa vs.\nAfrican D",           core["ages_cal_ka"]["OrdA_D"]/1e3,   "#756bb1"),
    ("African D vs.\nVindija Neanderthal",       core["ages_cal_ka"]["D_Vin"]/1e3,    "#756bb1"),
    ("Altai Denisovan vs.\nVindija Neanderthal", core["ages_cal_ka"]["Den_Vin"]/1e3,  "#756bb1"),
    ("Ordinary Africa vs.\nAltai Denisovan",     core["ages_cal_ka"]["OrdA_Den"]/1e3, "#756bb1"),
]
labels = [p[0] for p in pairs]
vals = [p[1] for p in pairs]
cols = [p[2] for p in pairs]
y = np.arange(len(pairs))
ax1.barh(y, vals, color=cols, height=0.60, edgecolor="#333333", linewidth=0.6)
ax1.axvline(1.5, color="#444444", linestyle="--", linewidth=1.1, alpha=0.85)
ax1.text(1.5, -0.58, "Pop A/B split (~1.5M)", fontsize=8.0, color="#333333", ha="center", va="bottom",
         bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.9))
for yi, v in zip(y, vals):
    ax1.text(max(v + 0.12, 1.62), yi, f"{v:.2f}M yrs", va="center", fontsize=8.5, fontweight="bold", color="#222222")
ax1.set_yticks(y)
ax1.set_yticklabels(labels, fontsize=8.5)
ax1.set_ylim(-0.75, len(pairs) - 0.35)
ax1.invert_yaxis()
ax1.set_xlim(0, 6.6)
ax1.set_xlabel("Split time (millions of years, calibrated)", fontsize=9)
ax1.set_title("A. Split ages at chr10 (clean 19.3-kb core)\nOrdinary = with Neanderthals; D + Denisovan = far", fontsize=9.8, fontweight="bold", loc="left", pad=12)
ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)
ax1.grid(axis="x", alpha=0.25)

# --- PANEL B: Fair baseline (39 random 34.3-kb African windows) ---
ax2 = fig.add_subplot(gs[0, 1])
metrics = [
    ("Ordinary Africa\nown diversity",      [r["t_AA_cal"]/1e3 for r in base],     full["ages_cal_ka"]["OrdA_OrdA"]/1e3, core["ages_cal_ka"]["OrdA_OrdA"]/1e3),
    ("Ordinary Africa\nvs. Neanderthal",    [r["t_AVin_cal"]/1e3 for r in base],   full["ages_cal_ka"]["OrdA_Vin"]/1e3,  core["ages_cal_ka"]["OrdA_Vin"]/1e3),
    ("Ordinary Africa\nvs. Denisovan",      [r["t_ADen_cal"]/1e3 for r in base],   full["ages_cal_ka"]["OrdA_Den"]/1e3,  core["ages_cal_ka"]["OrdA_Den"]/1e3),
    ("Denisovan\nvs. Neanderthal",          [r["t_DenVin_cal"]/1e3 for r in base], full["ages_cal_ka"]["Den_Vin"]/1e3,   core["ages_cal_ka"]["Den_Vin"]/1e3),
]
rng = np.random.default_rng(7)
for i, (lab, arr, v_full, v_core) in enumerate(metrics):
    arr = np.array(arr)
    ax2.boxplot([arr], positions=[i], widths=0.45, patch_artist=True, showfliers=False,
                boxprops=dict(facecolor="#d9e8f5", edgecolor="#2b8cbe", linewidth=1.1),
                medianprops=dict(color="#084594", linewidth=2.0),
                whiskerprops=dict(color="#2b8cbe"), capprops=dict(color="#2b8cbe"))
    jit = rng.normal(0, 0.065, size=len(arr))
    ax2.scatter(np.full(len(arr), i) + jit, arr, s=16, color="#6baed6", alpha=0.65, edgecolors="none", zorder=2)
    ax2.scatter([i - 0.11], [v_full], s=85, marker="D", color="#d7301f", edgecolor="black", linewidth=0.7, zorder=5,
                label="chr10 full 34.3 kb" if i == 0 else None)
    ax2.scatter([i + 0.11], [v_core], s=100, marker="*", color="#fe9929", edgecolor="black", linewidth=0.7, zorder=6,
                label="chr10 clean 19.3-kb core" if i == 0 else None)

ax2.axhline(1.5, color="#444444", linestyle="--", linewidth=1.0, alpha=0.8)
ax2.text(-0.43, 1.58, "1.5M yrs", fontsize=8.0, color="#444444", ha="left", va="bottom",
         bbox=dict(boxstyle="round,pad=0.1", facecolor="white", edgecolor="none", alpha=0.85))
ax2.set_xticks(range(len(metrics)))
ax2.set_xticklabels([m[0] for m in metrics], fontsize=8.5)
ax2.set_xlim(-0.5, 3.55)
ax2.set_ylim(0, 6.1)
ax2.set_ylabel("Age (millions of years, calibrated)", fontsize=9)
ax2.set_title("B. chr10 vs. 39 random 34.3-kb African windows\nOrdinary-Neand. is average; Denisovan beats 39/39", fontsize=9.8, fontweight="bold", loc="left", pad=12)
ax2.legend(loc="upper left", fontsize=8.4, frameon=True, facecolor="white", framealpha=0.95)
ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
ax2.grid(axis="y", alpha=0.25)

# --- PANEL C: Shared new mutations (full 34.3 kb, polarized by 3 apes) ---
ax3 = fig.add_subplot(gs[0, 2])
der = full["derived_patterns"]
cats = [
    ("Ordinary + Neanderthals\n(NOT in D or Denisovan)", der["sh_Ord_AnyNea_not_D"], "#2b8cbe"),
    ("African D + Denisovan\n(NOT in Ord or Neand.)",    der["sh_D_Den_not_Ord"],    "#e6550d"),
    ("Private to African D\n(absent in all others)",     der["priv_D_not_Ord_Den_Nea"], "#fd8d3c"),
    ("Private to Ordinary\n(Pop B stem test)",           der["priv_Ord_not_D_Den_Nea"], "#999999"),
    ("D + Denisovan + Neand.\n(Pop A stem test for D)",  der["sh_D_Den_AnyNea_not_Ord"], "#999999"),
    ("Ordinary + Denisovan\n(NOT in D)",                 der["sh_Ord_Den_not_D"],    "#999999"),
]
cy = np.arange(len(cats))
cvals = [c[1] for c in cats]
ccols = [c[2] for c in cats]
ax3.barh(cy, cvals, color=ccols, height=0.58, edgecolor="#333333", linewidth=0.6)
for yi, v in zip(cy, cvals):
    ax3.text(v + 0.7, yi, str(v), va="center", fontsize=9, fontweight="bold", color="#222222")
ax3.set_yticks(cy)
ax3.set_yticklabels([c[0] for c in cats], fontsize=8.3)
ax3.invert_yaxis()
ax3.set_xlim(0, 33)
ax3.set_xlabel("New mutations (full 34.3 kb)", fontsize=9)
ax3.set_title("C. Shared new mutations at chr10\n27 of 28 Ordinary ones are in Neanderthals", fontsize=9.8, fontweight="bold", loc="left", pad=12)
ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False)
ax3.grid(axis="x", alpha=0.25)

fig.suptitle("Stage Z6 (Untested Hypothesis): Did Ordinary African DNA at chr10 Come from Population B? — No, It Sits with Neanderthals",
             fontsize=12.6, fontweight="bold", y=0.95)
fig.text(0.5, 0.02,
         "Open data: gnomAD HGDP+1KG phased (Koenig 2024; Bergstrom 2020; 1000G), Altai Denisovan & Vindija/Altai Neanderthal snpAD (Pruefer 2014/2017), Ensembl 4-ape EPO alignments; model: Cousins, Scally & Durbin 2025 (Nat. Genet.).\n"
         "Clock: 0.5e-9/bp/yr scaled by local human-chimp divergence (fossil ages: Denisovan 65k, Vindija 52k, Altai Neand. 122k). Verdict: Ordinary = normal Population A; D + Denisovan = ~4.2-5.5M-year outlier branch.",
         ha="center", fontsize=8.0, color="#444444")

out_png = "/workspace/ghost-dna/followup/plots/stageZ6_population_B.png"
plt.savefig(out_png, dpi=160)
print("Saved", out_png)
