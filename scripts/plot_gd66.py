#!/usr/bin/env python3
"""GD-66 figure: rooted family trees (left-to-right) for top hits. UNTESTED HYPOTHESIS WORK."""
import sys, pickle, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
from trees_lib import leaves
OUT = "/workspace/ghost-dna/catalog/denisovan_origin/trees/"
P = pickle.load(open(OUT + "scratch_gd66_out.pkl", "rb")); OBJ = P["OBJ"]
rows = {r["locus"]: r for r in P["rows"]}
LAB = {"ape_anc": "Ape ancestor (root)", "afr_deep": "African deep copy", "afr_ord": "African ordinary copy", "papuan_deep": "Papuan deep copy",
       "ballito": "Ballito Bay (ancient S. African)", "denisovan": "Altai Denisovan fossil", "vindija": "Vindija Neanderthal",
       "altai_nea": "Altai Neanderthal", "chagyrskaya": "Chagyrskaya Neanderthal"}
DEEP = "#c0392b"; ORD = "#2c5f8a"; NEA = "#6b7b8c"; APE = "#444444"; OTH = "#b9770e"

def iter_nodes(nd):
    yield nd
    for c in nd.ch: yield from iter_nodes(c)

def order_leaves(tr, deepset):
    def rec(nd):
        if not nd.ch: return [nd.name]
        kids = sorted(nd.ch, key=lambda c: (0 if "ape_anc" in leaves(c) else (1 if set(leaves(c)) <= deepset else 2), -len(leaves(c))))
        out = []
        for c in kids: out += rec(c)
        return out
    return rec(tr)

def draw(ax, tr, sup, names, scale, deepset, title, subtitle):
    alln = frozenset(names)
    order = order_leaves(tr, deepset); n = len(order)
    ys = {nm: n - 1 - i for i, nm in enumerate(order)}
    X = {}
    def depth(nd, d):
        X[id(nd)] = d
        for c, l in zip(nd.ch, nd.ln): depth(c, d + max(l, 0) * scale)
    depth(tr, 0.0)
    tipx = {nd.name: X[id(nd)] for nd in iter_nodes(tr) if not nd.ch}
    maxd = max(tipx.values())
    def ypos(nd):
        if not nd.ch: return ys[nd.name]
        return float(np.mean([ypos(c) for c in nd.ch]))
    def deep_edge(nd): return set(leaves(nd)) <= deepset
    def rec(nd):
        y = ypos(nd); x = X[id(nd)]
        if nd.ch:
            yc = [ypos(c) for c in nd.ch]
            ax.plot([x, x], [min(yc), max(yc)], color="#555555", lw=2)
            for c in nd.ch:
                ax.plot([x, X[id(c)]], [ypos(c), ypos(c)], color=DEEP if deep_edge(c) else "#555555", lw=3 if (deep_edge(c) and c.ch) else 2)
                rec(c)
            s = frozenset(leaves(nd))
            if 1 < len(s) < len(alln) and "ape_anc" not in s:
                key = min([s, alln - s], key=lambda z: (len(z), sorted(z)))
                v = sup.get(key)
                if v is not None:
                    ax.text(x - 0.012 * maxd, y + 0.12, "%d%%" % round(100 * v), ha="right", va="bottom", fontsize=10.5, color="#111111")
    rec(tr)
    labx = maxd * 1.04
    for nm in order:
        c = DEEP if nm in deepset else (APE if nm == "ape_anc" else (NEA if "Neanderthal" in LAB[nm] else (OTH if nm == "ballito" else ORD)))
        ax.plot([tipx[nm], labx - 0.01 * maxd], [ys[nm], ys[nm]], color=c, lw=1, ls=":")
        ax.plot([tipx[nm]], [ys[nm]], marker="o", ms=5, color=c)
        ax.text(labx, ys[nm], LAB[nm], ha="left", va="center", fontsize=11.5, color=c, fontweight="bold" if nm in deepset else "normal")
    ax.set_xlim(-0.10 * maxd, maxd * 1.62); ax.set_ylim(-0.7, n - 0.3)
    ax.set_yticks([])
    ax.set_xlabel("millions of years, ape-calibrated (branch length)", fontsize=10)
    ax.tick_params(axis="x", labelsize=9.5)
    for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
    ax.set_title(title + "\n" + subtitle, fontsize=12.5, loc="left", pad=8, linespacing=1.3)
    ax.title.set_fontsize(12.5)

panels = [
 ("chr13_105866000", "chr13:105,866,000", "Deep copies in Africans, Papuans, Ballito Bay and the Altai Denisovan\nfossil form one tight group (100%)"),
 ("chr10_66426000", "chr10 Block D", "Deep copies group together (96%), but the Altai Denisovan copy\nis far from the African deep copy"),
 ("chr14_41646000", "chr14:41,646,000", "Papuan-shared: African and Papuan deep copies + Altai Denisovan\nfossil group together (100%)"),
 ("chr3_22870000", "chr3:22,870,000", "Papuan-shared: African and Papuan deep copies + Altai Denisovan\nfossil group together (100%)"),
]
fig = plt.figure(figsize=(10.8, 33.0), dpi=110); fig.patch.set_facecolor("white")
fig.text(0.5, 0.988, "Family trees of Denisovan-looking\nDNA stretches", ha="center", va="top", fontsize=22, fontweight="bold", linespacing=1.15)
fig.text(0.5, 0.948, "Rooted on the great-ape ancestor.  Untested hypothesis.", ha="center", va="top", fontsize=13, color="#444444")
fig.text(0.5, 0.933, "Red = the deep-copy group.   Blue = African ordinary copy.   Grey = Neanderthals.\nOrange = Ballito Bay when it does not carry the deep copy.\n% = how often the grouping held when the letters were resampled 200 times.",
         ha="center", va="top", fontsize=10.8, color="#333333", linespacing=1.3)
tops = [0.918, 0.766, 0.614, 0.462]; H = 0.150
for (key, title, sub), top in zip(panels, tops):
    ax = fig.add_axes([0.07, top - H, 0.90, H - 0.040])
    tr, sup, names, scale, deepset, bd = OBJ[key]
    draw(ax, tr, sup, names, scale, deepset, title, sub)

def fmt(x, nd=2):
    try: return ("%." + str(nd) + "f") % float(x)
    except: return "n/a"
def pct(v):
    try: return "%.0fth" % float(v)
    except: return "n/a"
lines = ["Local-clock and DNA-shuffling check", ""]
for key, title, _ in panels:
    r = rows[key]
    lines.append("%s" % title)
    lines.append("   split from Altai Denisovan copy: %s million yrs (all letters)," % fmt(r["split_all_apecal_Ma"]))
    tv = fmt(r["split_tv_scaled_apecal_Ma"])
    lines.append(("   %s million yrs (transversion-scaled)" % tv) if tv != "n/a" else "   transversion-scaled value not available (chimp comparison missing)")
    lines.append("   local change rate: %s x genome average (apes)" % fmt(r["ape_rate_ratio"]))
    lines.append("   DNA shuffling: deCODE %s, pyrho %s percentile" % (pct(r["decode_pctile_genome"]), pct(r["pyrho_pctile_genome"])))
    lines.append("")
lines += ["chr13:105,866,000 in detail:",
          "Only 3 letter differences separate the African deep",
          "copy from the Altai Denisovan copy, and all 3 are",
          "transversions. Dividing by the usual transversion",
          "share (about 1/3) turns 0.20 into 0.54 million yrs.",
          "Its local change rate is normal to slightly fast, and",
          "it sits on a DNA-shuffling hot spot, so it is not a",
          "slow, quiet spot: the match really is unusually tight.",
          "With only 3 differences, the exact age is uncertain.",
          "", "Untested hypothesis. Open data only."]
btop = tops[-1] - H - 0.012
axb = fig.add_axes([0.04, 0.010, 0.92, btop - 0.010]); axb.axis("off")
axb.add_patch(FancyBboxPatch((0.0, 0.0), 1.0, 1.0, boxstyle="round,pad=0.005", fc="#f4f6f7", ec="#999999", transform=axb.transAxes))
axb.text(0.03, 0.965, "\n".join(lines), va="top", ha="left", fontsize=11.2, linespacing=1.32)
fig.savefig(OUT + "top_hits_family_trees.png", dpi=110)
print("saved", btop)
