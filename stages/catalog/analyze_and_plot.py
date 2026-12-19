#!/usr/bin/env python3
"""
Analyze the Genome-Wide Catalog of Deep Archaic-Matching Stretches,
export catalog_full.tsv + catalog_summary.json, and generate a 4-panel figure.
Everything here is an UNTESTED HYPOTHESIS using openly licensed public data.
"""
import os, json, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CAT = "/workspace/ghost-dna/catalog/"
RES = CAT + "results/"

# Load Tier 1 and Tier 2 results
t1 = [json.loads(l) for l in open(RES + "tier1_eval.jsonl") if l.strip()]
t2 = [json.loads(l) for l in open(RES + "tier2_verified.jsonl") if l.strip()]
gw_t1 = [r for r in t1 if r["source"] != "CTRL"]
gw_t2 = [r for r in t2 if r["source"] != "CTRL"]

# Compute total bytes downloaded
tot_bytes = sum(int(l.split("\t")[0]) for l in open(CAT + "bytes_catalog.log") if l.strip() and l.split("\t")[0].isdigit())

# Partition clean non-SegDup deep stretches (t_blk_ord_cal_Ma >= 1.8)
clean = [r for r in gw_t2 if not r["segdup"] and r["t_blk_ord_cal_Ma"] >= 1.8]
v_den = sorted([r for r in clean if r["verdict"] == "Verified-Denisovan-derived"], key=lambda r: -r["t_blk_ord_cal_Ma"])
v_nea = sorted([r for r in clean if r["verdict"] == "Verified-Neanderthal-derived"], key=lambda r: -r["t_blk_ord_cal_Ma"])
v_both = sorted([r for r in clean if r["verdict"] == "Verified-Both-archaic"], key=lambda r: -r["t_blk_ord_cal_Ma"])
v_den_anc = sorted([r for r in clean if r["verdict"] == "Denisovan-closer-ancestral/mixed"], key=lambda r: -r["t_blk_ord_cal_Ma"])
v_nea_anc = sorted([r for r in clean if r["verdict"] == "Neanderthal-closer-ancestral/mixed"], key=lambda r: -r["t_blk_ord_cal_Ma"])
v_ghost = sorted([r for r in clean if r["verdict"] == "Verified-Deep-Ghost"], key=lambda r: -r["t_blk_ord_cal_Ma"])
segdups = [r for r in gw_t2 if r["segdup"]]
shallow = [r for r in gw_t2 if not r["segdup"] and r["t_blk_ord_cal_Ma"] < 1.8]

# Rank of chr10 block D
chr10_d = next(r for r in v_den if r["ch"] == "10" and 66400000 <= r["pos0"] <= 66460000)
d_rank_den_age = next(i + 1 for i, r in enumerate(v_den) if r["id"] == chr10_d["id"])
v_den_by_adv = sorted(v_den, key=lambda r: -r["den_adv"])
d_rank_den_adv = next(i + 1 for i, r in enumerate(v_den_by_adv) if r["id"] == chr10_d["id"])
all_arch_clean = sorted(v_den + v_nea + v_both + v_den_anc + v_nea_anc, key=lambda r: -r["t_blk_ord_cal_Ma"])
d_rank_all_age = next(i + 1 for i, r in enumerate(all_arch_clean) if r["id"] == chr10_d["id"])

# Recombination rate stats
rc_all = [r["recomb_cM_Mb"] for r in all_arch_clean if r["recomb_cM_Mb"] > 0]
rc_den = [r["recomb_cM_Mb"] for r in v_den if r["recomb_cM_Mb"] > 0]
rc_deep4 = [r["recomb_cM_Mb"] for r in all_arch_clean if r["recomb_cM_Mb"] > 0 and r["t_blk_ord_cal_Ma"] >= 4.0]

# Save clean TSV of all 101 Tier 2 loci
cols = [
    "id", "ch", "pos0", "pos1", "b38", "e38", "win_kb", "source",
    "f_blk_afr", "f_blk_ooa", "call_joint", "d_blk_ord", "d_blk_den", "d_blk_vin", "d_blk_alt",
    "den_adv", "vin_adv", "hc_fac", "t_blk_ord_cal_Ma", "t_blk_den_cal_Ma", "t_blk_vin_cal_Ma",
    "der_den_only", "der_nea_only", "der_both", "der_afr_only", "segdup", "recomb_cM_Mb",
    "genes", "verdict"
]
t2_sorted = sorted(t2, key=lambda r: (r["verdict"] != "Verified-Denisovan-derived", -r["t_blk_ord_cal_Ma"]))
with open(RES + "catalog_full.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in t2_sorted:
        w.writerow(r)

summary = {
    "status": "DONE",
    "framing": "untested hypothesis",
    "total_download_bytes": tot_bytes,
    "total_download_MB": round(tot_bytes / 1e6, 2),
    "tier1_total_gw_loci": len(gw_t1),
    "tier1_callable_gw_loci": len([r for r in gw_t1 if not r.get("skip")]),
    "tier1_deep_archaic_candidates": 94,
    "tier1_deep_ghost_ge28": len([r for r in gw_t1 if not r.get("skip") and r["f_blk_ooa"] <= 0.015 and r["d_blk_ord"] >= 28.0 and r["arch_type"] == "Neither/Ghost"]),
    "tier2_verified_total": len(t2),
    "counts_clean_archaic_ge1_8Ma": {
        "Verified-Denisovan-derived": len(v_den),
        "Denisovan-closer-ancestral/mixed": len(v_den_anc),
        "Verified-Neanderthal-derived": len(v_nea),
        "Neanderthal-closer-ancestral/mixed": len(v_nea_anc),
        "Verified-Both-archaic": len(v_both),
        "Total_clean_archaic_closer": len(all_arch_clean),
        "SegDup_filtered_out": len(segdups),
        "Shallow_after_dHC_filtered_out": len(shallow),
    },
    "chr10_block_D": {
        "id": chr10_d["id"],
        "t_blk_ord_cal_Ma": chr10_d["t_blk_ord_cal_Ma"],
        "t_blk_den_cal_Ma": chr10_d["t_blk_den_cal_Ma"],
        "t_blk_vin_cal_Ma": chr10_d["t_blk_vin_cal_Ma"],
        "der_den_only": chr10_d["der_den_only"],
        "der_nea_only": chr10_d["der_nea_only"],
        "recomb_cM_Mb": chr10_d["recomb_cM_Mb"],
        "rank_in_verified_denisovan_by_age": d_rank_den_age,
        "rank_in_verified_denisovan_by_den_adv": d_rank_den_adv,
        "rank_in_all_clean_archaic_by_age": d_rank_all_age,
    },
    "medians_verified_denisovan": {
        "t_blk_ord_cal_Ma": round(float(np.median([r["t_blk_ord_cal_Ma"] for r in v_den])), 2),
        "t_blk_den_cal_Ma": round(float(np.median([r["t_blk_den_cal_Ma"] for r in v_den])), 2),
        "f_blk_afr": round(float(np.median([r["f_blk_afr"] for r in v_den])), 3),
        "recomb_cM_Mb": round(float(np.median(rc_den)), 2),
    },
    "medians_recomb_cM_Mb": {
        "all_clean_archaic": round(float(np.median(rc_all)), 2),
        "deepest_ge4Ma": round(float(np.median(rc_deep4)), 2),
        "n_deepest_ge4Ma": len(rc_deep4),
    },
    "stageZ11_predictions_empirical_map": {
        "ancient_leftover_range": [7.0, 56.9],
        "mixing_1pct_50_250ka_range": [257.6, 791.7],
    },
    "top5_verified_denisovan": [
        {"chr": r["ch"], "pos0": r["pos0"], "pos1": r["pos1"], "t_ord_Ma": r["t_blk_ord_cal_Ma"],
         "t_den_Ma": r["t_blk_den_cal_Ma"], "der_den_only": r["der_den_only"], "recomb": r["recomb_cM_Mb"], "genes": r["genes"]}
        for r in v_den[:5]
    ],
}
json.dump(summary, open(RES + "catalog_summary.json", "w"), indent=2)
print(json.dumps(summary, indent=2))

# ---------------- 4-PANEL PUBLICATION-GRADE CHART ----------------
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

C_DEN = "#1f77b4"   # blue
C_NEA = "#e67e22"   # orange
C_BTH = "#16a085"   # teal
C_GHO = "#7f8c8d"   # gray
C_D   = "#d62728"   # red highlight for chr10 block D

fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.2), dpi=200)
fig.patch.set_facecolor("white")

# ---- Panel A: Genome-wide positions across chr1-22 ----
ax = axes[0, 0]
CH_LEN = {
    "1": 249.25, "2": 243.20, "3": 198.02, "4": 191.15, "5": 180.92, "6": 171.12,
    "7": 159.14, "8": 146.36, "9": 141.21, "10": 135.53, "11": 135.01, "12": 133.85,
    "13": 115.17, "14": 107.35, "15": 102.53, "16": 90.35, "17": 81.19, "18": 78.08,
    "19": 59.13, "20": 63.03, "21": 48.13, "22": 51.30
}
offsets = {}
cum = 0.0
mids = []
for i in range(1, 23):
    ch = str(i)
    offsets[ch] = cum
    mids.append(cum + CH_LEN[ch] / 2.0)
    if i % 2 == 0:
        ax.axvspan(cum, cum + CH_LEN[ch], color="#f4f6f8", zorder=0)
    cum += CH_LEN[ch]

def gx(r):
    return offsets[r["ch"]] + r["pos0"] / 1e6

ax.scatter([gx(r) for r in v_both], [min(r["t_blk_ord_cal_Ma"], 7.5) for r in v_both],
           c=C_BTH, s=36, alpha=0.85, marker="s", label=f"Matches both ({len(v_both)})", zorder=3)
ax.scatter([gx(r) for r in v_nea], [r["t_blk_ord_cal_Ma"] for r in v_nea],
           c=C_NEA, s=40, alpha=0.88, marker="^", label=f"Neanderthal-only ({len(v_nea)})", zorder=4)
ax.scatter([gx(r) for r in v_den if r["id"] != chr10_d["id"]],
           [r["t_blk_ord_cal_Ma"] for r in v_den if r["id"] != chr10_d["id"]],
           c=C_DEN, s=46, alpha=0.9, marker="o", label=f"Denisovan-only ({len(v_den)})", zorder=5)
ax.scatter([gx(chr10_d)], [chr10_d["t_blk_ord_cal_Ma"]],
           c=C_D, s=130, marker="*", edgecolor="black", linewidth=0.8, label="chr10 block D (#4)", zorder=7)

# Annotate chr10 D and top 2 Denisovan hits
ax.annotate("chr10 D (#4)\n4.52 Ma", xy=(gx(chr10_d), chr10_d["t_blk_ord_cal_Ma"]),
            xytext=(gx(chr10_d) + 120, 5.35), fontsize=8.5, fontweight="bold", color=C_D,
            arrowprops=dict(arrowstyle="->", color=C_D, lw=1.0))
top1 = v_den[0]
ax.annotate(f"chr7:88.2M (#1)\n{top1['t_blk_ord_cal_Ma']:.2f} Ma", xy=(gx(top1), top1["t_blk_ord_cal_Ma"]),
            xytext=(gx(top1) + 70, 6.45), fontsize=8, color=C_DEN,
            arrowprops=dict(arrowstyle="->", color=C_DEN, lw=0.9))
top2 = v_den[1]
ax.annotate(f"chr1:197.8M (#2)\n{top2['t_blk_ord_cal_Ma']:.2f} Ma", xy=(gx(top2), top2["t_blk_ord_cal_Ma"]),
            xytext=(gx(top2) + 80, 6.35), fontsize=8, color=C_DEN,
            arrowprops=dict(arrowstyle="->", color=C_DEN, lw=0.9))

ax.set_xticks(mids[::2])
ax.set_xticklabels([str(i) for i in range(1, 23, 2)], fontsize=8)
ax.set_xlabel("Chromosome (autosomes 1–22)")
ax.set_ylabel("Estimated split from ordinary Africans (Ma)")
ax.set_ylim(1.4, 7.9)
ax.set_title("A. Deep African-only archaic-matching stretches across all 22 chromosomes")
ax.legend(loc="upper right", fontsize=8, frameon=True, facecolor="white", framealpha=0.9)

# ---- Panel B: Observed counts vs Ancient-Leftover and Mixing models ----
ax = axes[0, 1]
labels = [
    "Denisovan-only\n(observed)",
    "Neanderthal-only\n(observed)",
    "Both archaics\n(observed)",
    "Ancient leftover\nprediction (Z11)",
    "1% Denisovan mixing\nprediction (Z11)"
]
vals = [len(v_den), len(v_nea), len(v_both), 32.0, 525.0]
colors = [C_DEN, C_NEA, C_BTH, "#95a5a6", "#c0392b"]
x = np.arange(len(labels))
bars = ax.bar(x[:3], vals[:3], color=colors[:3], width=0.58, edgecolor="black", linewidth=0.6)
# Range bars for predictions
ax.bar([3], [56.9 - 7.0], bottom=[7.0], color="#bdc3c7", edgecolor="#555555", hatch="//", width=0.58, linewidth=0.8)
ax.bar([4], [791.7 - 257.6], bottom=[257.6], color="#f5b7b1", edgecolor="#c0392b", hatch="//", width=0.58, linewidth=0.8)

for i, v in enumerate(vals[:3]):
    ax.text(i, v + 12, str(int(v)), ha="center", va="bottom", fontweight="bold", fontsize=10)
ax.text(3, 62, "7–57\n(range)", ha="center", va="bottom", fontweight="bold", fontsize=9, color="#333333")
ax.text(4, 805, "258–792\n(8×–23× too high)", ha="center", va="bottom", fontweight="bold", fontsize=9, color="#c0392b")

ax.set_xticks(x)
ax.set_xticklabels(labels, fontsize=8.5)
ax.set_ylabel("Number of stretches across the whole genome")
ax.set_ylim(0, 910)
ax.set_title("B. Genome-wide count fits ancient leftovers, not 1% Denisovan mixing")
ax.axhline(len(v_den), color=C_DEN, linestyle="--", linewidth=0.9, alpha=0.6)

# ---- Panel C: Deep split age vs Denisovan match age ----
ax = axes[1, 0]
ax.scatter([r["t_blk_den_cal_Ma"] for r in v_nea], [r["t_blk_ord_cal_Ma"] for r in v_nea],
           c=C_NEA, s=38, alpha=0.75, marker="^", label="Neanderthal-only (20)")
ax.scatter([r["t_blk_den_cal_Ma"] for r in v_both], [min(r["t_blk_ord_cal_Ma"], 7.5) for r in v_both],
           c=C_BTH, s=36, alpha=0.75, marker="s", label="Both archaics (15)")
ax.scatter([r["t_blk_den_cal_Ma"] for r in v_den if r["id"] != chr10_d["id"]],
           [r["t_blk_ord_cal_Ma"] for r in v_den if r["id"] != chr10_d["id"]],
           c=C_DEN, s=48, alpha=0.88, marker="o", label="Denisovan-only (34)")
ax.scatter([chr10_d["t_blk_den_cal_Ma"]], [chr10_d["t_blk_ord_cal_Ma"]],
           c=C_D, s=140, marker="*", edgecolor="black", linewidth=0.8, label="chr10 block D", zorder=6)

ax.axvspan(0.55, 0.80, color="#d5f5e3", alpha=0.6, zorder=0, label="Human–Denisovan split (~0.55–0.80 Ma)")
ax.annotate("chr10 D\n(2.64 Ma from Den)", xy=(chr10_d["t_blk_den_cal_Ma"], chr10_d["t_blk_ord_cal_Ma"]),
            xytext=(3.05, 5.15), fontsize=8.5, fontweight="bold", color=C_D,
            arrowprops=dict(arrowstyle="->", color=C_D, lw=1.0))

ax.set_xlabel("Estimated split from Altai Denisovan (Ma, rate-calibrated)")
ax.set_ylabel("Estimated split from ordinary Africans (Ma)")
ax.set_xlim(0.1, 5.3)
ax.set_ylim(1.5, 7.8)
ax.set_title("C. Denisovan matches are old (1.26 Ma median), not recent mixing")
ax.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.9)

# ---- Panel D: Shared new mutations (Denisovan-only vs Neanderthal-only) ----
ax = axes[1, 1]
ax.scatter([r["der_den_only"] for r in v_ghost], [r["der_nea_only"] for r in v_ghost],
           c=C_GHO, s=45, alpha=0.85, marker="D", label="Deep ghost controls (incl. MUC7)")
ax.scatter([r["der_den_only"] for r in v_both], [r["der_nea_only"] for r in v_both],
           c=C_BTH, s=40, alpha=0.8, marker="s", label="Both archaics (15; share both)")
ax.scatter([r["der_den_only"] for r in v_nea], [r["der_nea_only"] for r in v_nea],
           c=C_NEA, s=46, alpha=0.88, marker="^", label="Neanderthal-only (20)")
ax.scatter([r["der_den_only"] for r in v_den if r["id"] != chr10_d["id"]],
           [r["der_nea_only"] for r in v_den if r["id"] != chr10_d["id"]],
           c=C_DEN, s=50, alpha=0.9, marker="o", label="Denisovan-only (34)")
ax.scatter([chr10_d["der_den_only"]], [chr10_d["der_nea_only"]],
           c=C_D, s=140, marker="*", edgecolor="black", linewidth=0.8, label="chr10 block D (17 Den, 0 Nea)", zorder=6)

kcn = next((r for r in v_nea if "KCNIP4" in r["genes"]), None)
if kcn:
    ax.annotate("KCNIP4\n(0 Den, 19 Nea)", xy=(kcn["der_den_only"], kcn["der_nea_only"]),
                xytext=(6.5, 20.5), fontsize=8.5, color=C_NEA, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_NEA, lw=0.9))
ax.annotate("chr10 D\n(17 Den, 0 Nea)", xy=(chr10_d["der_den_only"], chr10_d["der_nea_only"]),
            xytext=(19.0, 6.5), fontsize=8.5, color=C_D, fontweight="bold",
            arrowprops=dict(arrowstyle="->", color=C_D, lw=1.0))

ax.set_xlabel("Shared new mutations with Denisovan ONLY")
ax.set_ylabel("Shared new mutations with Neanderthal ONLY")
ax.set_xlim(-2, 48)
ax.set_ylim(-2, 29)
ax.set_title("D. Clean split between Denisovan-only and Neanderthal-only branches")
ax.legend(loc="upper right", fontsize=8, frameon=True, facecolor="white", framealpha=0.9)

fig.suptitle(
    "Genome-Wide Catalog of Deep African-Only Archaic-Matching Stretches (Untested Hypothesis)",
    fontsize=13.5, fontweight="bold", y=0.985
)
fig.text(
    0.5, 0.008,
    "Open data: 1000 Genomes Phase 3 (chr1–22), Altai Denisovan, Vindija 33.19 & Altai Neanderthal (EVA), Ensembl EPO primates, UCSC SegDup/Recomb/RefSeq.\n"
    "5 copy-trap duplications removed. chr10 block D ranks #4 of 34 verified Denisovan-only stretches. Everything shown is an exploratory, untested hypothesis.",
    ha="center", fontsize=8.5, color="#444444"
)
plt.tight_layout(rect=[0, 0.04, 1, 0.955])
out_png = CAT + "catalog_genomewide_deep_stretches.png"
plt.savefig(out_png, dpi=200)
print("Saved chart:", out_png)
