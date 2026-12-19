#!/usr/bin/env python3
"""GD-63 summary figure for Test #3 and Test #4. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import os
O = os.path.dirname(os.path.abspath(__file__)) + "/"  # repo copy: read/write next to this script
rows = list(csv.DictReader(open(O + "denisovan_origin_step3_step4.tsv"), delimiter="\t"))
S = json.load(open(O + "summary_step3_step4.json"))
def fl(x):
    try: return float(x)
    except: return np.nan
# order: Block D first, then the 8 Test-1 clues, then the rest
rows.sort(key=lambda r: (0 if r["is_chr10_blockD"] == "True" else (1 if r["test1_path1_clue"] == "True" else 2), r["stretch"]))
cols = [("den_match_blk", "Altai\nDenisovan"), ("vin_match_blk", "Vindija\nNeander-\nthal"), ("altnea_match_blk", "Altai\nNeander-\nthal"), ("chag_match_blk", "Chagyr-\nskaya\nNeander-\nthal"),
        ("ballito", "Ballito Bay\nancient\nSouth\nAfrican"), ("OCN", "Oceanian\ncarriers\n(of 56)"), ("EAS", "East\nAsian\ncarriers"), ("SAS", "South\nAsian\ncarriers"), ("EUR", "European\ncarriers")]
fig = plt.figure(figsize=(8.4, 17.2), dpi=150)
ax = fig.add_axes([0.0, 0.0, 1.0, 1.0]); ax.set_xlim(0, 100); ax.set_ylim(0, 200); ax.axis("off")
fig.patches.append(Rectangle((0, 0), 1, 1, transform=fig.transFigure, color="white", zorder=-1))
ax.text(50, 197.5, "Denisovan-looking DNA in Africans:\nwho else carries it?", ha="center", va="top", fontsize=19, fontweight="bold")
ax.text(50, 189.6, "Checks 3 and 4 on the 34 stretches. Untested hypothesis,\nnot a proven discovery.", ha="center", va="top", fontsize=12.5, color="#444444")

# summary boxes
def box(y0, h, title, lines, color):
    ax.add_patch(Rectangle((3, y0), 94, h, facecolor=color, edgecolor="#999999", lw=1))
    ax.text(5, y0 + h - 1.3, title, fontsize=13.5, fontweight="bold", va="top")
    ax.text(5, y0 + h - 4.0, "\n".join(lines), fontsize=11.3, va="top", linespacing=1.35)
a = S["all_34"]; p = S["test1_path1_clue_8"]
box(166.5, 19.0, "Check 3: Neanderthals and an ancient African",
    ["Neanderthals (Vindija, Altai, Chagyrskaya): the deep copy is fully", 
     "  present in NONE of the 34 stretches. 32 of 34: missing in all three.",
     "  2 of 34: only a partial match in all three (chr5:29626000, chr6:127044000).",
     "Ballito Bay (South African hunter-gatherer, ~2,000 years ago):", 
     "  clearly carries the deep copy at 6 of 34 stretches, including chr10 Block D.",
     "All 34 stretches are found across West, East and southern African groups."], "#eef4fa")
ocn = [o for o in S["oceanian_carrier_stretches"] if int(o["carriers_OCN"]) >= 2]
box(147.3, 18.2, "Check 4: Oceanians (who carry DNA from southern Denisovans)",
    ["The African deep copy shows up in Oceanians at %d of 34 stretches." % len(ocn),
     "Those Oceanian copies match the Altai (northern) Denisovan closely",
     "  (90-100%% of the tell-tale letters), so they look like the same DNA.",
     "At the other stretches it was not seen in Oceanians. That is weaker",
     "  evidence, because DNA matching Denisovans is only a few %% of a Papuan genome.",
     "chr3:143410000 is also common in Europeans and Asians: a widespread old variant."], "#fdf3e7")

# table
top = 130.0; rh = 2.45
x0 = 27.0; cw = 8.0
ax.text(3, top + 9.2, "Each row is one stretch. Numbers = %% of tell-tale letters that match the African deep copy.", fontsize=10.5, va="bottom")
ax.text(3, top + 7.2, "Carrier columns = number of DNA copies carrying the deep copy.", fontsize=10.5, va="bottom")
for j, (k, lab) in enumerate(cols):
    ax.text(x0 + cw * j + cw / 2, top + 0.6, lab, ha="center", va="bottom", fontsize=8.2, fontweight="bold", linespacing=1.1)
ax.text(3, top + 0.6, "stretch", fontsize=9.5, fontweight="bold", va="bottom")
def shade_match(v):
    if not np.isfinite(v): return "#dddddd"
    if v >= 0.65: return "#2a9d8f"
    if v >= 0.35: return "#e9c46a"
    return "#eeeeee"
def txtcol(v):
    return "white" if np.isfinite(v) and v >= 0.65 else "black"
for i, r in enumerate(rows):
    y = top - (i + 1) * rh
    if i % 2 == 0: ax.add_patch(Rectangle((2.5, y), 95, rh, facecolor="#f7f7f7", edgecolor="none", zorder=0))
    lab = "chr10 Block D" if r["is_chr10_blockD"] == "True" else r["stretch"].replace("_", ":")
    star = " *" if r["test1_path1_clue"] == "True" else ""
    bold = r["is_chr10_blockD"] == "True" or r["test1_path1_clue"] == "True"
    ax.text(3, y + rh / 2, lab + star, fontsize=9.6, va="center", fontweight="bold" if bold else "normal")
    for j, (k, _) in enumerate(cols):
        x = x0 + cw * j
        if k.endswith("match_blk"):
            v = fl(r[k]); ax.add_patch(Rectangle((x + 0.3, y + 0.25), cw - 0.6, rh - 0.5, facecolor=shade_match(v), edgecolor="#bbbbbb", lw=0.5))
            ax.text(x + cw / 2, y + rh / 2, "%d" % round(100 * v), ha="center", va="center", fontsize=9, color=txtcol(v))
        elif k == "ballito":
            v = fl(r["ballito_blk_read_frac_tv"]) if r["ballito_blk_read_frac_tv"] != "" else fl(r["ballito_blk_read_frac"])
            ax.add_patch(Rectangle((x + 0.3, y + 0.25), cw - 0.6, rh - 0.5, facecolor=shade_match(v), edgecolor="#bbbbbb", lw=0.5))
            ax.text(x + cw / 2, y + rh / 2, "%d" % round(100 * v), ha="center", va="center", fontsize=9, color=txtcol(v))
        else:
            n = int(r["carriers_%s" % k])
            c = "#2a9d8f" if n >= 2 else ("#d9efe9" if n == 1 else "#eeeeee")
            ax.add_patch(Rectangle((x + 0.3, y + 0.25), cw - 0.6, rh - 0.5, facecolor=c, edgecolor="#bbbbbb", lw=0.5))
            ax.text(x + cw / 2, y + rh / 2, str(n), ha="center", va="center", fontsize=9, color="white" if n >= 2 else "black")
bottom = top - len(rows) * rh
# highlight boxes around block D and P1 rows
nP1 = sum(r["test1_path1_clue"] == "True" for r in rows)
ax.add_patch(Rectangle((2.5, top - rh), 95, rh, facecolor="none", edgecolor="#d62828", lw=2))
ax.add_patch(Rectangle((2.5, top - (1 + nP1) * rh), 95, nP1 * rh, facecolor="none", edgecolor="#1d3557", lw=1.6))
ly = bottom - 1.6
ax.add_patch(Rectangle((3, ly - 1.2), 3, 1.2, facecolor="#2a9d8f")); ax.text(7, ly - 0.6, "65% or more: carries the deep copy", fontsize=9.5, va="center")
ax.add_patch(Rectangle((50, ly - 1.2), 3, 1.2, facecolor="#e9c46a")); ax.text(54, ly - 0.6, "35-65%: partial match", fontsize=9.5, va="center")
ax.add_patch(Rectangle((3, ly - 3.2), 3, 1.2, facecolor="#eeeeee", edgecolor="#bbbbbb")); ax.text(7, ly - 2.6, "under 35%: deep copy missing", fontsize=9.5, va="center")
ax.text(50, ly - 2.6, "* = one of the 8 'clue' stretches from check 1", fontsize=9.5, va="center")
notes = [
 "chr10 Block D (red box): missing in all 3 Neanderthals, carried by Ballito Bay,",
 "   and not seen in Oceanians, East Asians, South Asians or Europeans.",
 "The 8 check-1 clue stretches (blue box): all missing in all 3 Neanderthals.",
 "   Only chr13:105866000 is in Ballito Bay, and it is also in 12 Oceanian copies.",
 "Ballito Bay is one person with two copies, so 'not seen' there does not mean absent.",
]
ax.text(3, ly - 5.2, "\n".join(notes), fontsize=10.3, va="top", linespacing=1.4)
fig.savefig(O + "denisovan_origin_step3_step4.png")
print("saved", bottom, ly)
