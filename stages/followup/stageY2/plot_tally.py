import json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
Y2 = "/workspace/ghost-dna/followup/stageY2/"
A = json.load(open(Y2 + "results/stageY2_block_archaic.json")); C = json.load(open(Y2 + "results/stageY2_baseline_compare.json")); B = json.load(open(Y2 + "results/stageY2_baseline_block_archaic.json"))
lab = {'chr1_153520':'chr1:153.5 Mb','chr2_139957':'chr2:140.0','chr2_213525':'chr2:213.5','chr5_35539':'chr5:35.5','chr5_105089':'chr5:105.1','chr9_117892':'chr9:117.9','chr9_118072':'chr9:118.1','chr10_64745':'chr10:64.75 (next to D)','chr10_120660':'chr10:120.7','chr11_127670':'chr11:127.7','chr15_59732':'chr15:59.7','chr15_60147':'chr15:60.1','chr17_39008':'chr17:39.0','chr20_6371':'chr20:6.4','chr21_24805':'chr21:24.8','chr10_D':'chr10:64.7 block D'}
def eligible(b): return b["kind"] in ("African-only", "non-African") or (b["OutOfAfrica"][0] / b["OutOfAfrica"][1] <= 0.005)
rows = []
for nm, r in A.items():
    best = None
    for b in r["blocks"]:
        if not eligible(b): continue
        m = b["metrics"]; d = m["den"]
        if d["block"] is None: continue
        ordd = (d["ordinary_african"] + d["ordinary_nonafrican"]) / 2; nd = m["diag_allele_shared"]["den"][1]
        denlike = b["verdict"].startswith("Denisovan-like (near"); score = (denlike, nd >= 25, -d["block"])
        if best is None or score > best[0]: best = (score, dict(den=d["block"], ordn=ordd, nd=nd, verdict=b["verdict"], kind=b["kind"], n=b["n"], pan=b["PanAfrican"][0] / b["PanAfrican"][1], tract=b["tract_kb"]))
    rows.append((nm, None if best is None else best[1]))
rows.append(("chr10_D", dict(den=0.026, ordn=0.13, nd=26, verdict="Denisovan-like (near letter-for-letter)", kind="African-only", n=0, pan=0.134, tract=34.3)))
def tier(x):
    if x is None: return "none"
    if x["verdict"].startswith("Denisovan-like (near"): return "solid" if x["nd"] >= 25 else "short"
    return "deep"
T = {nm: tier(x) for nm, x in rows}
solid = [n for n, t in T.items() if t == "solid"]; short = [n for n, t in T.items() if t == "short"]; deep = [n for n, t in T.items() if t == "deep"]; none = [n for n, t in T.items() if t == "none"]
print("solid", len(solid), solid); print("short", len(short), short); print("deep", len(deep), deep); print("none", len(none), none)
# baseline: best eligible block per window with archaic data
bs = 0; bshort = 0; bres = {}
for nm, r in B.items():
    ok = [b for b in r["blocks"] if eligible(b) and b["verdict"].startswith("Denisovan-like (near")]
    s = [b for b in ok if b["metrics"]["diag_allele_shared"]["den"][1] >= 25]
    bres[nm] = dict(solid=len(s) > 0, den_like=len(ok) > 0)
bsolid = sum(v["solid"] for v in bres.values()); bany = sum(v["den_like"] for v in bres.values()); print("baseline solid", bsolid, "any Den-like", bany, bres)
tab = C["tab"]
json.dump(dict(tiers=T, rows={n: x for n, x in rows}, baseline_den=bres), open(Y2 + "results/stageY2_tally.json", "w"), indent=1)
col = dict(solid="#1b7837", short="#7fbf7b", deep="#c2a5cf", none="#bbbbbb"); txt = dict(solid="Matches Denisovan almost letter-for-letter", short="Matches Denisovan, but only a short stretch", deep="Odd block, but not Denisovan or Neanderthal", none="No unusually different block here")
fig = plt.figure(figsize=(15.5, 9.2)); gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1], wspace=0.33)
ax = fig.add_subplot(gs[0]); order = sorted(rows, key=lambda t: ({"solid": 0, "short": 1, "deep": 2, "none": 3}[T[t[0]]], (t[1] or {}).get("den", 1)))
for i, (nm, x) in enumerate(order):
    y = len(order) - i
    if x is None: ax.text(0.3, y, "no block found that is 2x more different", va="center", fontsize=9, color="#555"); 
    else:
        ax.plot([x["den"] * 100, x["ordn"] * 100], [y, y], color="#999", lw=1.5, zorder=1); ax.scatter([x["ordn"] * 100], [y], color="#555", s=55, zorder=2); ax.scatter([x["den"] * 100], [y], color=col[T[nm]], s=95, edgecolor="k", zorder=3)
ax.set_yticks([len(order) - i for i in range(len(order))]); ax.set_yticklabels([lab[n] for n, _ in order], fontsize=10)
ax.set_ylim(0.4, len(order) + 0.6); ax.set_xlabel("Out of 100 variable DNA spots, how many differ from the Denisovan", fontsize=10.5); ax.set_xlim(0, 20); ax.grid(axis="x", alpha=.3)
ax.set_title("A. Do the 16 special spots carry Denisovan-looking DNA?\ncolored dot = the odd block, gray dot = ordinary people there", fontsize=11, loc="left")
from matplotlib.lines import Line2D
ax.legend([Line2D([], [], marker="o", ls="", color=col[k], mec="k", ms=9) for k in ("solid", "short", "deep")] + [Line2D([], [], marker="o", ls="", color="#555", ms=7)], ["%s (%d)" % (txt[k], len({"solid": solid, "short": short, "deep": deep}[k])) for k in ("solid", "short", "deep")] + ["Ordinary people at that spot"], loc="upper center", bbox_to_anchor=(0.45, -0.1), fontsize=9, framealpha=.95)
ax2 = fig.add_subplot(gs[1]); cats = ["Has an odd block\nonly Africans carry", "Block is very odd\nand long (D-like)", "Block matches\nthe Denisovan\nalmost exactly"]
dv = [tab["afr2"]["drivers"] / 16, tab["afr3_long"]["drivers"] / 16, len(solid) / 16]; rv = [tab["afr2"]["baseline"] / 40, tab["afr3_long"]["baseline"] / 40, bsolid / 40]
x = np.arange(3); w = .38; b1 = ax2.bar(x - w / 2, [100 * v for v in dv], w, color="#1b7837", label="16 special spots"); b2 = ax2.bar(x + w / 2, [100 * v for v in rv], w, color="#f1a340", label="40 random spots")
for r_, v, n in zip(b1, dv, (16, 16, 16)): ax2.text(r_.get_x() + r_.get_width() / 2, 100 * v + 1.5, "%d/16" % round(v * 16), ha="center", fontsize=9.5)
for r_, v, k in zip(b2, rv, [tab["afr2"]["baseline"], tab["afr3_long"]["baseline"], bsolid]): ax2.text(r_.get_x() + r_.get_width() / 2, 100 * v + 1.5, "%d/40" % k, ha="center", fontsize=9.5)
ax2.set_xticks(x); ax2.set_xticklabels(cats, fontsize=10); ax2.set_ylim(0, 100); ax2.set_ylabel("% of spots"); ax2.legend(fontsize=9.5, loc="upper right")
ax2.set_title("B. 16 special spots vs. 40 random spots\n(40-kb windows, same method)", fontsize=11, loc="left")
fig.suptitle("Untested hypothesis: odd Africa-only DNA blocks turn up at random, but a near-perfect Denisovan match rarely does", fontsize=13, y=1.0)
fig.text(0.01, -0.09, "Data: gnomAD HGDP+1KG phased (Koenig 2024; Bergstrom 2020; 1000 Genomes), Altai Denisovan (Pruefer 2014), Vindija Neanderthal (Pruefer 2017). The 16 spots were picked partly because they looked Denisovan-like, so panel A is partly built in.", fontsize=7.8, color="#444")
import os; os.makedirs("/workspace/ghost-dna/followup/plots", exist_ok=True); fig.savefig("/workspace/ghost-dna/followup/plots/stageY2_13loci_baseline.png", dpi=130, bbox_inches="tight")
