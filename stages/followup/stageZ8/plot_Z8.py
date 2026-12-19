# Stage Z8 Summary Chart (plain-English labels, no jargon, no probability scores)
import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Z8 = "/workspace/ghost-dna/followup/stageZ8/"
clk = {r["id"]: r for r in json.load(open(Z8 + "results/clock_summary.json"))}
chr10 = json.load(open("/workspace/ghost-dna/followup/stageZ6/results/chr10_popB.json"))["full_34kb_all3arch"]
b40 = json.load(open("/workspace/ghost-dna/followup/stageZ6/results/baseline_40.json"))
b_aden = np.array([r["t_ADen_cal"] for r in b40]) / 1000.0  # Ma
b_med = float(np.median(b_aden))
b_max = float(np.max(b_aden))
b_q25, b_q75 = np.percentile(b_aden, [25, 75])

# Ordered rows: chr10 D benchmark first, then positive control, Durvasula 2020, Hammer 2011, Stage Y2, controls
ORDER = [
    ("chr10_D",   "chr10 block D (reference)",          True),
    ("MUC7",      "MUC7 (Xu 2017 ghost control)",       False),
    ("KCNIP4",    "KCNIP4 (Durvasula 2020)",            False),
    ("HSD17B2",   "HSD17B2 (Durvasula 2020)",           False),
    ("NF1",       "NF1 (Durvasula 2020)",               False),
    ("MTFR2",     "MTFR2 (Durvasula 2020, real gene)",  False),
    ("MTBP",      "MTBP* (not in Durvasula 2020)",      False),
    ("4qMB179",   "4qMB179 (Hammer 2011)",              False),
    ("chr11_127", "chr11:127.7 (non-archaic control)",  False),
    ("HLA_A",     "HLA-A (immune-gene control)",        False),
    ("HLA_B",     "HLA-B (immune-gene control)",        False),
    ("APOL1",     "APOL1 (selection control)",          False),
]

labels, b_oa, b_den, b_vin = [], [], [], []
sh_den, sh_nea, priv_b = [], [], []

for key, lab, is_ref in ORDER:
    labels.append(lab)
    if is_ref:
        a = chr10["ages_cal_ka"]
        d = chr10["derived_patterns"]
        b_oa.append(a["OrdA_D"] / 1000.0)
        b_den.append(a["D_Den"] / 1000.0)
        b_vin.append(a["D_Vin"] / 1000.0)
        sh_den.append(d["sh_D_Den_not_Ord"])
        sh_nea.append(d["sh_D_AnyNea_not_Ord"])
        priv_b.append(d["priv_D_not_Ord_Den_Nea"])
    else:
        r = clk[key]
        a = r["ages_cal_ka"]
        d = r["derived"]
        b_oa.append(a["B_OA"] / 1000.0)
        b_den.append(a["B_Den"] / 1000.0)
        b_vin.append(a["B_Vin"] / 1000.0)
        sh_den.append(d["sh_Blk_Den_only_not_Ord_Nea"])
        sh_nea.append(d["sh_Blk_Nea_only_not_Ord_Den"])
        priv_b.append(d["priv_Blk_not_Ord_Arch"])

y = np.arange(len(ORDER))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.5, 6.8), gridspec_kw={"width_ratios": [1.35, 1.0]}, sharey=True)
fig.subplots_adjust(left=0.23, right=0.97, top=0.84, bottom=0.14, wspace=0.10)

# Highlight reference row
for ax in (ax1, ax2):
    ax.axhspan(-0.48, 0.48, color="#fff3cd", alpha=0.75, zorder=0)
    ax.axhline(0.5, color="#cc9a06", lw=1.0, ls="-", alpha=0.7)

# Panel A: Calibrated split ages (Ma)
ax1.axvspan(b_q25, b_q75, color="#e9ecef", alpha=0.9, zorder=0, label="Middle half of 39 random stretches (1.2–1.8M yr)")
ax1.axvline(b_max, color="#6c757d", ls="--", lw=1.1, zorder=1, label=f"Oldest of 39 random stretches ({b_max:.2f}M yr)")

for i in range(len(ORDER)):
    vals = [b_oa[i], b_den[i], b_vin[i]]
    ax1.plot([min(vals), max(vals)], [i, i], color="#adb5bd", lw=1.5, zorder=2)

ax1.scatter(b_oa,  y, s=68, color="#495057", marker="o", zorder=4, label="African stretch vs. Ordinary Africans")
ax1.scatter(b_den, y, s=78, color="#d9480f", marker="D", zorder=5, label="African stretch vs. Siberian Denisovan")
ax1.scatter(b_vin, y, s=68, color="#1971c2", marker="s", zorder=4, label="African stretch vs. Vindija Neanderthal")

# Annotate chr10 D and KCNIP4 cleanly
ax1.annotate("Denisovan closest (2.4M; 1.1M in core)", xy=(b_den[0] + 0.15, -0.08), xytext=(5.15, -0.05),
             va="center", fontsize=8.1, color="#b5330a", fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="#d9480f", lw=1.1, connectionstyle="arc3,rad=-0.12"),
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#d9480f", alpha=0.95))
ax1.annotate("Neanderthal closest (0.71M; mirror of chr10 D)", xy=(b_vin[2] + 0.15, 2.0), xytext=(4.35, 2.0),
             va="center", fontsize=8.1, color="#1864ab", fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="#1971c2", lw=1.1),
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#1971c2", alpha=0.95))

ax1.set_yticks(y)
ax1.set_yticklabels(labels, fontsize=9.2)
ax1.invert_yaxis()
ax1.set_xlim(0, 11.5)
ax1.set_xlabel("Estimated split age (millions of years, human-chimp calibrated)", fontsize=9.5)
ax1.set_title("A. How old is each African stretch, and which ancient human is closest?", fontsize=10.5, fontweight="bold", loc="left", pad=10)
ax1.legend(loc="center right", bbox_to_anchor=(0.99, 0.48), fontsize=8.0, frameon=True, facecolor="white", framealpha=0.96)
ax1.spines["top"].set_visible(False); ax1.spines["right"].set_visible(False)
ax1.grid(axis="x", alpha=0.25)

# Panel B: Shared new mutations (not in ordinary Africans)
h = 0.26
ax2.barh(y - h, sh_den, height=h, color="#d9480f", edgecolor="#333333", lw=0.4, label="Shared with Siberian Denisovan only")
ax2.barh(y,     sh_nea, height=h, color="#1971c2", edgecolor="#333333", lw=0.4, label="Shared with Neanderthal only")
ax2.barh(y + h, priv_b, height=h, color="#6c757d", edgecolor="#333333", lw=0.4, label="Unique to African stretch (neither archaic)")

for i in range(len(ORDER)):
    if sh_den[i] > 0: ax2.text(sh_den[i] + 0.6, i - h, str(sh_den[i]), va="center", fontsize=8.0, color="#b5330a", fontweight="bold")
    if sh_nea[i] > 0: ax2.text(sh_nea[i] + 0.6, i,     str(sh_nea[i]), va="center", fontsize=8.0, color="#1864ab", fontweight="bold")
    if priv_b[i] > 0: ax2.text(priv_b[i] + 0.6, i + h, str(priv_b[i]), va="center", fontsize=8.0, color="#343a40")

ax2.set_xlim(0, 56)
ax2.set_xlabel("New mutations carried by the African stretch (absent in ordinary Africans)", fontsize=9.5)
ax2.set_title("B. Shared new mutations with ancient humans", fontsize=10.5, fontweight="bold", loc="left", pad=10)
ax2.legend(loc="lower right", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.95)
ax2.spines["top"].set_visible(False); ax2.spines["right"].set_visible(False)
ax2.grid(axis="x", alpha=0.25)

fig.suptitle("Stage Z8 (Untested Hypothesis): None of the 11 Candidate Stretches Look Like chr10 Block D",
             fontsize=13.0, fontweight="bold", y=0.95)
fig.text(0.5, 0.025,
         "Open data: gnomAD HGDP+1KG phased (Koenig 2024; Bergstrom 2020; 1000G), Altai Denisovan & Vindija/Altai Neanderthal snpAD (Pruefer 2014/2017), Ensembl 4-ape EPO alignments.\n"
         "Clock: 0.5e-9/letter/year scaled by local human-chimp difference (fossil ages: Denisovan 65k, Vindija 52k, Altai Neand. 122k). *MTBP was suggested by the AI model but does not appear in Durvasula 2020 (MTFR2 is the actual gene).",
         ha="center", fontsize=7.9, color="#444444")

out_png = "/workspace/ghost-dna/followup/plots/stageZ8_candidates.png"
plt.savefig(out_png, dpi=160)
print("Saved", out_png)
