#!/usr/bin/env python3
"""GD-62 summary figure. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
O = "/workspace/ghost-dna/catalog/denisovan_origin/"
rows = list(csv.DictReader(open(O + "denisovan_origin_34.tsv"), delimiter="\t"))
S = json.load(open(O + "summary_step1_step2.json"))
def fl(x):
    try: return float(x)
    except: return np.nan
rows = sorted(rows, key=lambda r: fl(r["split_den_apecal_Ma_all"]))
COL = {"<300 ka": "#2a9d8f", "300-500 ka": "#8ab17d", "500 ka-1.2 Ma": "#e9c46a", ">1.2 Ma": "#e76f51"}
fig = plt.figure(figsize=(8.2, 17.6), dpi=150)
gs = fig.add_gridspec(3, 1, height_ratios=[1.0, 3.3, 1.25], hspace=0.55, left=0.25, right=0.96, top=0.875, bottom=0.13)
fig.suptitle("Where did the Denisovan-looking stretches\nin African DNA come from?", fontsize=19, fontweight="bold", y=0.982)
fig.text(0.5, 0.925, "Two checks on 34 stretches found mostly in Africans.\nUntested hypothesis - not a proven discovery.", ha="center", fontsize=12.5, color="#444444")

# panel 1: shared letters
ax = fig.add_subplot(gs[0])
t = S["step1"]["totals_across_34"]
vals = [t["s1_new_shared"], t["s1_anc_shared"]]
nc = [t["s1_new_shared_noncpg"], t["s1_anc_shared_noncpg"]]
y = [1, 0]
ax.barh([1.18, 0.18], vals, height=0.36, color=["#457b9d", "#a8dadc"], label="all letters")
ax.barh([0.82, -0.18], nc, height=0.36, color=["#1d3557", "#6c9fbf"], label="skipping letters that change often")
for yy, v in zip([1.18, 0.18], vals): ax.text(v + 12, yy, str(v), va="center", fontsize=12)
for yy, v in zip([0.82, -0.18], nc): ax.text(v + 12, yy, str(v), va="center", fontsize=12)
ax.set_yticks([1.0, 0.0]); ax.set_yticklabels(["Shared NEW\nletters", "Shared OLD\nape-like letters"], fontsize=12)
ax.set_xlim(0, 1000); ax.set_xlabel("count across all 34 stretches", fontsize=11)
ax.set_title("Check 1a: letters the African stretch and the\nDenisovan share, that most Africans lack", fontsize=13.5, loc="left")
ax.legend(fontsize=10, loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=2, frameon=False)
ax.set_ylim(-0.55, 1.55)
for s in ("top", "right"): ax.spines[s].set_visible(False)

# panel 2: split times
ax = fig.add_subplot(gs[1])
labels = []
for i, r in enumerate(rows):
    v = fl(r["split_den_apecal_Ma_all"])
    ax.barh(i, v, color=COL[r["bucket_apecal"]], edgecolor="black" if r["is_chr10_blockD"] == "True" else "none", linewidth=2.2)
    lab = "chr%s:%s" % (r["ch"], r["hg19_start"])
    if r["is_chr10_blockD"] == "True": lab = "chr10 Block D"
    labels.append(lab)
ax.set_yticks(range(len(rows))); ax.set_yticklabels(labels, fontsize=10)
for tick, r in zip(ax.get_yticklabels(), rows):
    if r["is_chr10_blockD"] == "True": tick.set_fontweight("bold")
ax.axvline(0.3, color="k", ls=":", lw=1); ax.axvline(1.2, color="k", ls="--", lw=1)
ax.set_xlim(0, 4.3); ax.set_xlabel("estimated years since the African copy and the Denisovan's copy split (millions)", fontsize=11)
b = S["step1"]["buckets_apecal"]
ax.set_title("Check 1b: how long ago the African copy and the\nDenisovan's copy split apart", fontsize=13.5, loc="left")
from matplotlib.patches import Patch
leg = [Patch(color=COL[k], label="%s: %d stretches" % ({"<300 ka": "under 300,000", "300-500 ka": "300,000-500,000", "500 ka-1.2 Ma": "500,000 to 1.2 million", ">1.2 Ma": "over 1.2 million"}[k], b.get(k, 0))) for k in ["<300 ka", "300-500 ka", "500 ka-1.2 Ma", ">1.2 Ma"]]
ax.legend(handles=leg, fontsize=10, loc="lower right", frameon=True, title="split-time groups", title_fontsize=10)
ax.text(1.22, 0.2, "1.2 million", fontsize=9, rotation=90, va="bottom")
ax.text(0.31, 0.2, "300,000", fontsize=9, rotation=90, va="bottom")
for s in ("top", "right"): ax.spines[s].set_visible(False)

# panel 3: scissors
ax = fig.add_subplot(gs[2])
afr = [fl(r["s2_afr_tract_kb"]) for r in rows]
den = [fl(r["s2_den_tract_kb"]) if r["s2_den_any_censored"] != "True" and fl(r["s2_den_core_signal"]) > 0 else np.nan for r in rows]
bins = np.arange(0, 170, 10)
ax.hist(afr, bins=bins, color="#457b9d", alpha=0.85, label="in African carriers (median %d kb)" % np.median(afr))
ax.hist([x for x in den if x == x], bins=bins, color="#e76f51", alpha=0.6, label="in the Denisovan (median %d kb)" % np.nanmedian(den))
ax.set_xlabel("length of the matching piece (thousand DNA letters, kb)", fontsize=11)
ax.set_ylabel("stretches", fontsize=11)
ax.set_title("Check 2 (scissors test): how long is the matching piece?", fontsize=13.5, loc="left")
ax.legend(fontsize=10, frameon=False, loc="upper right")
bp = S["step2"]["breakpoints"]
txt = ("Ends in the same place: both ends %d, one end %d, neither end %d.\n"
       "%d of the %d with both ends the same sit next to a DNA 'cut-here' hotspot.\n"
       "Short pieces with matching ends fit an old leftover, but hotspots can\n"
       "cut every copy in the same place, so this check cannot settle it alone."
       % (bp.get("both ends similar", 0), bp.get("one end similar", 0), bp.get("both ends different", 0),
          S["step2"]["shared_end_on_hotspot_among_both_similar"], S["step2"]["both_similar_count"]))
fig.text(0.06, 0.015, txt, fontsize=10.5, va="bottom")
fig.savefig(O + "denisovan_origin_step1_step2.png")
print("saved")
