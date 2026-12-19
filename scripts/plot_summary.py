#!/usr/bin/env python3
"""GD-77 figure: ancient African skeletons x 34 Denisovan-looking stretches. UNTESTED HYPOTHESIS WORK."""
import csv, os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch, Rectangle
O = os.path.dirname(os.path.abspath(__file__)) + "/"
rows = list(csv.DictReader(open(O + "ancient_africa_34_matrix.tsv"), delimiter="\t"))
samples = ["BallitoBayA", "Mota_I5950", "ShumLaka_I10872"]
labels = {"BallitoBayA": "Ballito Bay A\nSouth Africa\n~2,000 yrs", "Mota_I5950": "Mota\nEthiopia\n~4,500 yrs",
          "ShumLaka_I10872": "Shum Laka I10872\nCameroon\n~7,800 yrs"}
stretches = sorted({(int(r["stretch_no"]), r["stretch"], r["highlight"]) for r in rows})
code = {"Present (high-confidence)": 3, "Partial/Heterozygous": 2, "Absent (ordinary)": 1, "Too low coverage": 0}
M = np.full((len(samples), 34), np.nan); FLAG = {}
for r in rows:
    i = samples.index(r["sample"]); j = int(r["stretch_no"]) - 1
    M[i, j] = code[r["call"]]
    FLAG[(i, j)] = r
cmap = ListedColormap(["#cfcfcf", "#f7f7f7", "#f6b26b", "#2e7d32"])
norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
fig = plt.figure(figsize=(20, 10.6))
ax = fig.add_axes([0.13, 0.43, 0.85, 0.40])
ax.imshow(M, cmap=cmap, norm=norm, aspect="auto")
for i in range(len(samples)):
    for j in range(34):
        r = FLAG[(i, j)]
        if M[i, j] == 0:
            txt = "low"
        else:
            f = r["deep_read_fraction_tv"] if r["call_basis"].startswith("transv") else r["deep_read_fraction_all"]
            txt = "%d%%" % round(float(f) * 100) if f != "" else ""
        if r["call_basis"].startswith("all sites"): txt += "*"
        ax.text(j, i, txt, ha="center", va="center", fontsize=8.5, color="white" if M[i, j] == 3 else "black")
        if r["damage_sensitive_flag"] == "yes" and M[i, j] != 0:
            ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#c00000", lw=2.2))
ax.set_xticks(range(34))
ax.set_xticklabels([str(n) for n, s, hl in stretches], fontsize=10)
for t, (n, s, hl) in zip(ax.get_xticklabels(), stretches):
    if hl: t.set_fontweight("bold")
    if "Papuan" in hl: t.set_color("#6a1b9a")
    elif hl: t.set_color("#0b3d91")
ax.set_yticks(range(len(samples)))
ax.set_yticklabels([labels[s] for s in samples], fontsize=10)
ax.set_xticks(np.arange(-0.5, 34, 1), minor=True); ax.set_yticks(np.arange(-0.5, len(samples), 1), minor=True)
ax.grid(which="minor", color="#bbbbbb", lw=0.8); ax.tick_params(which="minor", length=0)
ax.set_xlabel("Stretch number (1-34, ordered by chromosome; key below).  Bold blue = spotlight stretch;  bold purple = shared with Papuans (26 = chr13 is both)", fontsize=10, labelpad=6)
fig.suptitle("Older ancient African skeletons at the 34 Denisovan-looking stretches (untested hypothesis)", fontsize=15, y=0.975)
fig.text(0.5, 0.905, "Number in each cell = share of reads carrying the deep-copy letter, at damage-safe (transversion) sites;  * = fewer than 5 damage-safe sites covered, so all sites were used.\n"
         "Red outline = the call changes when damage-prone sites are included.   Taforalt (~15,000 yrs, Morocco): no indexed open shotgun genome available, not scored.",
         ha="center", fontsize=10)
# stretch key: 6 columns x 6 rows, placed individually
fig.text(0.5, 0.315, "Stretch key (hg19 positions)", ha="center", va="top", fontsize=10, fontweight="bold")
ncol = 6; nrow = 6
for idx, (n, st, hl) in enumerate(stretches):
    col = idx // nrow; rr = idx % nrow
    x = 0.045 + col * 0.16; y = 0.285 - rr * 0.024
    short = {"chr10 Block D": "Block D", "chr13 hotspot": "hotspot", "chr17 young-split": "young split", "chr10:57,462,000": "oldest", "Papuan-shared": "Papuan-shared"}
    tags = [short.get(h.strip(), h.strip()) for h in hl.split(";")] if hl else []
    txt = "%d: %s%s" % (n, st, ("  [" + ", ".join(tags) + "]") if tags else "")
    colr = "#6a1b9a" if "Papuan" in hl else ("#0b3d91" if hl else "black")
    fig.text(x, y, txt, ha="left", va="top", fontsize=8.8, color=colr, fontweight="bold" if hl else "normal")
handles = [Patch(facecolor="#2e7d32", label="Present, high-confidence (share >= 80%: deep copy on both copies)"),
           Patch(facecolor="#f6b26b", label="Partial / heterozygous (25-80%: deep copy on one copy)"),
           Patch(facecolor="#f7f7f7", edgecolor="#999999", label="Absent (ordinary, share < 25%)"),
           Patch(facecolor="#cfcfcf", edgecolor="#999999", label="Too low coverage (< 5 diagnostic sites covered)")]
fig.legend(handles=handles, loc="lower center", ncol=4, fontsize=10, frameon=False, bbox_to_anchor=(0.5, 0.0))
fig.savefig(O + "ancient_africa_34_summary.png", dpi=130)
print("saved")
