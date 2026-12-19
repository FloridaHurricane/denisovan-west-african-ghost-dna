import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
Y = "/workspace/ghost-dna/followup/stageY/"; F = "/workspace/ghost-dna/followup/"
H = json.load(open(Y + "results/stageY_hgdp_D.json")); S = json.load(open(Y + "results/stageY_scan_clusters.json")); DC = json.load(open(Y + "results/stageY_D_class_metrics.json")); M = json.load(open(Y + "results/stageY_ils_math.json")); loci = {l["name"]: l for l in json.load(open(Y + "results/loci.json"))}
hs = np.load(Y + "results/hap_scores_chr10D.npz", allow_pickle=True); score = hs["score"].astype(float); mden = hs["mden"]; reg = hs["region"]; ds = hs["dataset"]; pop = hs["pop"]
fig, ax = plt.subplots(2, 3, figsize=(18, 10.5)); fig.suptitle("Stage Y: who carries the chr10 'ghost-like' DNA block (D), and is it a lone oddity?   [untested hypothesis, plain-English view]", fontsize=13)
# A: D by region
a = ax[0, 0]; hr = H["HGDP_by_region"]; names = [("AFRICA", "Africa\n(HGDP)"), ("MIDDLE_EAST", "Middle East"), ("EUROPE", "Europe"), ("CENTRAL_SOUTH_ASIA", "Central/\nSouth Asia"), ("EAST_ASIA", "East Asia"), ("AMERICA", "Americas"), ("OCEANIA", "Oceania\n(Papua,\nBougainville)")]
vals = [100 * hr[k]["D"] / hr[k]["n_hap"] for k, _ in names]; cols = ["#c0392b" if v > 0 else "#7f8c8d" for v in vals]
a.bar(range(len(names)), vals, color=cols)
for i, (k, _) in enumerate(names): a.text(i, vals[i] + 0.6, "%d of %d" % (hr[k]["D"], hr[k]["n_hap"]), ha="center", fontsize=9)
a.set_xticks(range(len(names))); a.set_xticklabels([n for _, n in names], fontsize=8); a.set_ylabel("% of DNA copies that are block D"); a.set_ylim(0, 19); a.set_title("A. Block D in every HGDP world region\n(copies of D / DNA copies checked)")
# B: archaic mismatch strip
b = ax[0, 1]; ok = np.isin(ds, ["1KG", "HGDP"]); isD = (score >= 0.8) & ok
grp = [("Block D\ncarriers", isD), ("Africans\nwithout D", ok & ~isD & (((ds == "1KG") & (reg == "1KG_AFR")) | ((ds == "HGDP") & (reg == "AFRICA")))), ("Middle East\nwithout D", ok & ~isD & (reg == "MIDDLE_EAST")), ("Papua +\nBougainville", (ds == "HGDP") & (reg == "OCEANIA")), ("Europe, Asia,\nAmericas", ok & ~isD & (((ds == "1KG") & np.isin(reg, ["1KG_EUR", "1KG_EAS", "1KG_SAS", "1KG_AMR"])) | ((ds == "HGDP") & np.isin(reg, ["EUROPE", "EAST_ASIA", "CENTRAL_SOUTH_ASIA", "AMERICA"]))))]
rng = np.random.default_rng(0)
for i, (nm, m) in enumerate(grp):
    v = mden[m] * 100; b.scatter(rng.normal(i, .12, len(v)), v, s=4 if len(v) > 300 else 14, alpha=.35 if len(v) > 300 else .8, c=["#c0392b", "#2c6e9b", "#8e44ad", "#27ae60", "#7f8c8d"][i])
    b.hlines(np.median(v), i - .3, i + .3, color="k", lw=2)
b.set_xticks(range(len(grp))); b.set_xticklabels([g for g, _ in grp], fontsize=8); b.set_ylabel("% of spots that differ from the Denisovan genome"); b.set_title("B. How Denisovan-like is each DNA copy at the D block?\nlower = closer. Papuans: none are close (lowest 12.7%; D is ~2.6%)"); b.set_ylim(0, 22)
# C: scan scatter
c = ax[0, 2]; pts = []
for nm, v in S.items():
    if nm == "chr10_D": continue
    for k, cl in enumerate([c_ for c_ in v["clusters"] if c_["ratio"] >= 2.0 and c_["n"] <= 700]):
        pts.append((nm, 100 * cl["PanAfrican"][0] / cl["PanAfrican"][1], 100 * (cl["Papuan"][0] + cl["Bougainville"][0]) / (cl["Papuan"][1] + cl["Bougainville"][1]), cl["n"]))
for nm, x, y, n in pts: c.scatter(x, y, s=30 + n / 3, c="#2c6e9b" if y < 5 else "#27ae60", alpha=.75, edgecolor="k", lw=.4)
dx = 100 * DC["D_PanAfrican"][0] / DC["D_PanAfrican"][1]; c.scatter(dx, 0, s=260, marker="*", c="#c0392b", edgecolor="k", zorder=5); c.annotate("chr10 block D", (dx, 0), (dx - 5, 7), arrowprops=dict(arrowstyle="->"), fontsize=9)
for nm, x, y, n in pts:
    if y >= 30: c.annotate("chr5:35.5 Mb block\n(Papuan-type)", (x, y), (x + 4, y - 3), fontsize=8)
c.set_xlabel("% of African DNA copies carrying the odd block"); c.set_ylabel("% of Papuan/Bougainville copies"); c.set_title("C. Odd blocks at the 16 driver spots\n(dot size = copies; most are African-only)", fontsize=10)
# D: tract length
d = ax[1, 0]; rows = []
for nm, v in S.items():
    if nm == "chr10_D": continue
    cl = v["clusters"][0]; rows.append((nm, cl.get("tract_kb", 0), cl.get("touches_window_edge", False), v["window_kb"]))
rows.sort(key=lambda r: -r[1]); xs = np.arange(len(rows) + 1); lens = [34.3] + [r[1] for r in rows]; trunc = [False] + [r[2] for r in rows]
d.bar(xs, lens, color=["#c0392b"] + ["#2c6e9b" if not t else "#9fc5e8" for t in trunc]); d.set_xticks(xs); d.set_xticklabels(["chr10 D"] + [r[0].replace("chr", "") for r in rows], rotation=70, ha="right", fontsize=7); d.set_ylabel("length of the odd block (kb)"); d.axhline(34.3, ls=":", c="k", lw=.8)
d.set_title("D. Length of the odd block at each spot\n(pale = cut off by the 40-kb window we could afford, so 'at least')")
# E: divergence ratio
e = ax[1, 1]; rr = []
for nm, v in S.items():
    if nm == "chr10_D": continue
    cl = v["clusters"][0]; rr.append((nm, cl["d_between_per_kb"] / cl["d_nonmember_per_kb"]))
rr.sort(key=lambda r: -r[1]); tr = DC["tract_distance_per_kb"]; dr = tr["D_vs_ordinaryAfrican"] / tr["ordAfr_vs_ordAfr"]
e.bar(range(len(rr) + 1), [dr] + [r[1] for r in rr], color=["#c0392b"] + ["#2c6e9b"] * len(rr)); e.axhline(1, c="k", lw=.8); e.set_xticks(range(len(rr) + 1)); e.set_xticklabels(["chr10 D"] + [r[0].replace("chr", "") for r in rr], rotation=70, ha="right", fontsize=7)
e.set_ylabel("how many times more different from\nordinary people than two ordinary people are"); e.set_title("E. The odd blocks are 2-7x more different than normal\n(chr10 D: %.1fx)" % dr)
# F: ILS
f = ax[1, 2]; T = np.linspace(15000, 35000, 100)
for r, lab, ls in ((0.52e-8, "0.52 cM/Mb (this spot)", "-"), (1.2e-8, "1.2 cM/Mb (genome average)", "--")):
    f.semilogy(T, np.exp(-r * 34261 * T), c="#2c6e9b", ls=ls, label="one lineage, %s" % lab); f.semilogy(T, (1 + 2 * r * 34261 * T) * np.exp(-2 * r * 34261 * T), c="#c0392b", ls=ls, label="two lineages meeting, %s" % lab)
f.axvspan(20000, 30000, color="gold", alpha=.25); f.set_ylim(1e-10, 1); f.set_xlabel("generations back (20,000-30,000 = 580-870 thousand years)"); f.set_ylabel("chance a 34-kb piece stays unbroken"); f.legend(fontsize=6.5, loc="lower left")
sm = [x for x in M["ILS_simulation"] if x["N_human"] == 10000]
f.set_title("F. Could a 34-kb 'ancient leftover' survive by chance?\nSimulated pieces this long in the whole genome (20k/25k/30k gen):\n%s (lowest-recombination case)" % " / ".join("%.1f" % x["tracts_ge34kb_genome_0.52"] for x in sm), fontsize=9)
plt.tight_layout(rect=[0, 0, 1, .95]); plt.savefig(F + "plots/stageY_papuan_and_scan.png", dpi=105)
