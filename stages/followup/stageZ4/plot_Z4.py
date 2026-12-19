# Stage Z4 plain-English 3-panel figure: rooted tree + split-time comparison + bimodal gap.
# Untested hypothesis work.
import json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

Z4 = "/workspace/ghost-dna/followup/stageZ4/"
res = json.load(open(Z4 + "results/stageZ4_summary.json"))
det = json.load(open(Z4 + "results/chr10D_tree_detail.json"))
dists = np.load(Z4 + "results/chr10D_dists.npz")
pan_d = dists["pan_d"]

# Compute local human-chimp mu calibration factor for each locus
hc_fac = {}
for t in json.load(open(Z4 + "results/targets.json")):
    nm = t["name"]
    a = np.load(Z4 + f"ancestral/{nm}.npz")
    ok = (a["h"] > 0) & (a["c"] > 0)
    hc_fac[nm] = float((a["h"][ok] != a["c"][ok]).mean()) / 0.0123 if ok.sum() > 0 else 1.0

fig = plt.figure(figsize=(17.5, 6.8))
gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.25, 1.0], wspace=0.45)

# === PANEL A: Schematic Rooted Family Tree of chr10 block D ===
ax = fig.add_subplot(gs[0])
ax.set_xlim(-0.3, 12.8); ax.set_ylim(-0.3, 10.2); ax.axis("off")
ax.set_title("A. Rooted family tree at chr10 block D\n(rooted with chimp, gorilla & orangutan)", fontsize=11, loc="left", fontweight="bold")

# Draw clean phylogram with branch labels
# Root at (0.3, 5.0)
def seg(x0, y0, x1, y1, col="#333", lw=2.2):
    ax.plot([x0, x1], [y0, y1], color=col, lw=lw, solid_capstyle="round")

# Root stub to Ancestral outgroup
seg(0.3, 9.2, 1.5, 9.2, "#777", 1.8)
seg(0.3, 5.0, 0.3, 9.2, "#777", 1.8)
ax.text(1.7, 9.2, "Ancestral DNA\n(3 great apes agree)", va="center", fontsize=9, color="#555")

# Main split: Ordinary Humans vs (Altai Denisovan + African D)
seg(0.3, 5.0, 1.2, 5.0, "#333", 2.2)
seg(1.2, 1.8, 1.2, 6.6, "#333", 2.2)

# Ordinary humans branch (bottom)
seg(1.2, 1.8, 6.2, 1.8, "#555", 2.4)
# Fan for ordinary humans
for yy, lbl in [(0.7, "Ordinary Eurasians & Papuans"), (1.8, "Ordinary Africans (non-D)"), (2.8, "Ordinary San & Mbuti (non-D)")]:
    seg(6.2, 1.8, 7.0, yy, "#777", 1.6)
    ax.text(7.2, yy, lbl, va="center", fontsize=8.5, color="#444")
ax.text(3.7, 1.35, "100% bootstrap", ha="center", fontsize=8.2, color="#555", style="italic")

# Shared (African D + Altai Denisovan) stem
seg(1.2, 6.6, 4.6, 6.6, "#1b7837", 3.2)
ax.text(2.9, 7.05, "17 shared mutations\n(92.5% bootstrap;\n99.5% in core)", ha="center", va="bottom", fontsize=8.3, color="#1b7837", fontweight="bold")

# Split between Altai Denisovan and African D
seg(4.6, 4.8, 4.6, 8.1, "#1b7837", 2.6)

# Altai Denisovan branch (top)
seg(4.6, 8.1, 7.6, 8.1, "#d95f02", 2.6)
ax.scatter([7.6], [8.1], color="#d95f02", s=70, zorder=5)
ax.text(7.8, 8.1, "Altai Denisovan\n(~65k yrs old)", va="center", fontsize=9, color="#b34d00", fontweight="bold")
ax.text(6.1, 8.35, "19.5 private\nmutations", ha="center", va="bottom", fontsize=8.2, color="#b34d00")

# African D stem & tight cluster (middle)
seg(4.6, 4.8, 6.4, 4.8, "#1b7837", 2.6)
ax.text(5.5, 5.1, "6 private\n(99% sister)", ha="center", va="bottom", fontsize=8.2, color="#1b7837")
# Fan of African D copies
for yy, lbl in [(3.8, "San, Mbuti, Biaka D"), (4.5, "West & East African D"), (5.2, "Middle East D (11)"), (5.9, "Ballito Bay A (~1.9k BP)")]:
    seg(6.4, 4.8, 7.2, yy, "#1b7837", 1.8)
    ax.text(7.4, yy, lbl, va="center", fontsize=8.4, color="#145a29")

# Callout box at bottom
ax.text(0.2, -0.15, "Key nesting test: 0 mutations inside African D are\nshared with Denisovan -> Denisovan is OUTSIDE D.", fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.35", fc="#f4f9f4", ec="#1b7837", lw=1.0))

# === PANEL B: Split time from Altai Denisovan (African blocks vs Papuan controls) ===
ax2 = fig.add_subplot(gs[1])
lab_map = {
    'chr10_D': 'chr10:64.7 block D\n(clean 19 kb core)',
    'chr1_153520': 'chr1:153.5 (AFR)',
    'chr2_139957': 'chr2:140.0 (AFR)',
    'chr2_213525': 'chr2:213.5 (AFR)',
    'chr9_118072_afr': 'chr9:118.1 (AFR block)',
    'chr10_120660': 'chr10:120.7 (AFR)',
    'chr15_60147': 'chr15:60.1 (AFR)',
    'chr20_6371': 'chr20:6.4 (AFR-mostly)',
    'chr21_24805': 'chr21:24.8 (AFR-mostly)',
    'chr9_118072_pap': 'chr9:118.1 (Papuan ctrl)',
    'chr9_117892_pap': 'chr9:117.9 (Papuan ctrl)',
    'chr5_35539_pap': 'chr5:35.5 (Papuan ctrl)',
}

rows_b = []
for r in res:
    nm = r["locus"]
    is_pap = "Papuan" in r["block_label"]
    fac = hc_fac.get(nm, 1.0)
    if nm == "chr10_D":
        # Use clean core (15-34.3 kb) for fair comparison (also annotate full 34 kb!)
        t_raw = det["core_15_34kb"]["tsplit_BD_ka"]
        t_cal = (t_raw - 32.5) / fac + 32.5
        key = "chr10_D"
    elif nm == "chr9_118072":
        t_cal = (r["tsplit_B_den_ka"] - 32.5) / fac + 32.5
        key = "chr9_118072_pap" if is_pap else "chr9_118072_afr"
    elif is_pap:
        t_cal = (r["tsplit_B_den_ka"] - 32.5) / fac + 32.5
        key = nm + "_pap"
    else:
        t_cal = (r["tsplit_B_den_ka"] - 32.5) / fac + 32.5
        key = nm
    rows_b.append((lab_map.get(key, nm), t_cal, is_pap, nm == "chr10_D"))

# Sort: Papuan controls at bottom, African blocks sorted by age
rows_b.sort(key=lambda x: (0 if x[2] else 1, x[1]))
ys = np.arange(len(rows_b))
cols = ["#e66101" if r[2] else ("#005a32" if r[3] else "#41ab5d") for r in rows_b]

ax2.axvspan(200, 350, color="#fdb863", alpha=0.28, label="Known Papuan-Denisovan\nsplit range (~200-350k yrs)")
ax2.axvline(600, color="#555", ls="--", lw=1.3, label="Human-Denisovan\npopulation split (~600k yrs)")
ax2.barh(ys, [r[1] for r in rows_b], color=cols, height=0.68, edgecolor="#222", lw=0.6)
for y, (lb, val, is_pap, is_d) in zip(ys, rows_b):
    ax2.text(val + 25, y, f"{val:,.0f}k", va="center", fontsize=8.3, fontweight="bold" if (is_d or is_pap) else "normal")

ax2.set_yticks(ys); ax2.set_yticklabels([r[0] for r in rows_b], fontsize=8.4)
ax2.set_xlabel("Estimated split time from Altai Denisovan\n(thousands of years, calibrated by human-chimp rate)", fontsize=9.2)
ax2.set_xlim(0, 1850)
ax2.set_title("B. How long ago did each block split\nfrom Altai Denisovan?", fontsize=11, loc="left", fontweight="bold")
ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.95)
ax2.grid(axis="x", alpha=0.25)

# === PANEL C: Bimodal gap at chr10 block D ===
ax3 = fig.add_subplot(gs[2])
bins = np.arange(0, 95, 3)
ax3.hist(pan_d, bins=bins, color="#3182bd", edgecolor="white", lw=0.5)
ax3.axvspan(24.0, 44.6, color="#fee08b", alpha=0.38)
ax3.annotate("Block D\n(179 copies)", xy=(5, 135), xytext=(15, 240), ha="center", fontsize=8.8, fontweight="bold", color="#1b7837",
             arrowprops=dict(arrowstyle="->", color="#1b7837", lw=1.2))
ax3.annotate("Almost empty gap\n(only 2 copies!)", xy=(34, 10), xytext=(34, 165), ha="center", fontsize=8.6, color="#995500", fontweight="bold",
             arrowprops=dict(arrowstyle="->", color="#995500", lw=1.2))
ax3.annotate("Ordinary African\ncopies (1,159)", xy=(68, 220), xytext=(68, 285), ha="center", fontsize=8.8, color="#2b5c8f", fontweight="bold")
ax3.set_xlabel("DNA differences from block D\n(across 1,340 Pan-African copies)", fontsize=9.2)
ax3.set_ylabel("Number of African DNA copies", fontsize=9.2)
ax3.set_ylim(0, 480)
ax3.set_title("C. Sharp gap at chr10 block D\n(no gradual African cousins)", fontsize=11, loc="left", fontweight="bold")
ax3.grid(axis="y", alpha=0.25)

fig.suptitle("Stage Z4 (untested hypothesis): African Denisovan-like blocks are NOT recent (~200-350k) Denisovan loans, nor does Denisovan nest inside them",
             fontsize=12.2, fontweight="bold", y=1.01)
fig.text(0.01, -0.05, "Data: gnomAD HGDP+1KG phased (Koenig 2024; Bergstrom 2020; 1000G), Altai Denisovan snpAD (Pruefer 2014), Ensembl EPO/LASTZ great-ape outgroups, Ballito Bay A (Schlebusch 2017).\nClock assumes mutation rate 0.5e-9/bp/yr, Altai Denisovan fossil age ~65k yrs, scaled by local human-chimp divergence. chr10 block D full 34.3 kb gives ~2,405k (core 15-34.3 kb: ~1,375k calibrated, ~1,090k uncalibrated).",
         fontsize=7.6, color="#444")

out_png = "/workspace/ghost-dna/followup/plots/stageZ4_direction_tree.png"
fig.savefig(out_png, dpi=140, bbox_inches="tight")
print("Saved", out_png)
