import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
Z = "/workspace/ghost-dna/followup/stageZ3/"; o = json.load(open(Z + "results/stageZ3_results.json"))
fig, ax = plt.subplots(2, 2, figsize=(15, 11)); fig.patch.set_facecolor("white")
def bars(a, labels, ests, los, his, colors, width=0.7, x=None):
    x = np.arange(len(ests)) if x is None else x
    a.bar(x, ests, width, color=colors, yerr=[np.array(ests) - np.array(los), np.array(his) - np.array(ests)], capsize=4, ecolor="#333")
    for xi, e in zip(x, ests): a.text(xi, 0.62, "%.2f" % e, ha="center", color="white", fontsize=11, fontweight="bold")
    a.set_xticks(x); a.set_xticklabels(labels, fontsize=9.5); a.axhline(1, color="gray", lw=1, ls="--"); a.set_ylim(0.6, 1.95)
C = {"S": "#c0392b", "PO": "#e08e0b", "N": "#7f8c8d", "U": "#8e44ad"}
# A
a = ax[0, 0]; rc = o["R_by_class"]; po = o["R_by_post"]["P+O"]
items = [("Random stretches\n(no ghost call)", rc["N"]["chr1_17"], C["N"]), ("Called, only some\npeople share it", {k: rc["P"]["chr1_17"][k] * 0 + 0 for k in ("est", "lo", "hi")}, None), ("Called, all six\ngroups share it", rc["S"]["chr1_17"], C["S"])]
# combine P and O (the two "not shared by everyone" classes) from per-class numbers weighted by n
def comb(d1, d2):
    n1, n2 = d1["n"], d2["n"]; return {k: (d1[k] * n1 + d2[k] * n2) / (n1 + n2) for k in ("est", "lo", "hi")}
PO = comb(rc["P"]["chr1_17"], rc["O"]["chr1_17"])
ests = [rc["N"]["chr1_17"], PO, rc["S"]["chr1_17"], rc["S"]["chr18_22_stageU"]]
bars(a, ["Random stretches\n(no ghost call)", "Called, but not\nshared by all", "Called, shared by\nall six groups", "Same, earlier test\n(chr 18-22 only)"], [e["est"] for e in ests], [e["lo"] for e in ests], [e["hi"] for e in ests], [C["N"], C["PO"], C["S"], C["U"]])
a.set_title("A. Do the called stretches really stand out?\n(1.0 = same as the DNA next to it; higher = more different)", fontsize=11.5, loc="left"); a.set_ylabel("How different the stretch is from its surroundings")
a.text(0.02, 0.97, "chr 1-17: %s called stretches\nchr 18-22: %s" % ("{:,}".format(o["counts"]["tracts_by_class_chr1_17"]["S"] + o["counts"]["tracts_by_class_chr1_17"]["P"] + o["counts"]["tracts_by_class_chr1_17"]["O"]), "earlier test"), transform=a.transAxes, va="top", fontsize=8.5, color="#444")
# B
a = ax[0, 1]; ps = o["R_by_post"]["S"]; rb = o["robustness"]["S_by_post_without_chr8_16"]; labs = ["<=0.97", "0.98", ">=0.99"]; x = np.arange(3); w = 0.27
for k, (nm, getter, col) in enumerate([("chr 1-17 (all)", lambda l: ps[l]["chr1_17"], C["S"]), ("chr 1-17 without chr 8 + 16", lambda l: rb[l], "#e67e22"), ("earlier test, chr 18-22", lambda l: ps[l]["chr18_22_stageU"], C["U"])]):
    e = [getter(l) for l in labs]; xs = x + (k - 1) * w
    a.bar(xs, [v["est"] for v in e], w, color=col, label=nm, yerr=[[v["est"] - v["lo"] for v in e], [v["hi"] - v["est"] for v in e]], capsize=3, ecolor="#333")
a.set_xticks(x); a.set_xticklabels(["Lower TRACE\nconfidence", "Medium", "Highest TRACE\nconfidence (>=0.99)"]); a.axhline(1, color="gray", lw=1, ls="--"); a.set_ylim(0.9, 2.0); a.legend(loc="upper left", fontsize=9)
a.set_title("B. Shared stretches: does more confidence = more different DNA?\n(slope is real but much gentler than the earlier chr 18-22 test hinted)", fontsize=11.5, loc="left")
# C
a = ax[1, 0]; cp = o["cross_panel"]; names = ["YRI", "Mbuti", "San", "EUR", "EAS"]; pretty = ["Yoruba\n(1000G)", "Mbuti\n(HGDP, 24 copies)", "San\n(HGDP, 12 copies)", "Europeans\n(1000G)", "East Asians\n(1000G)"]; x = np.arange(5); w = 0.27
for k, (key, nm, col) in enumerate([("N", "random stretches", C["N"]), ("S_lowconf", "shared, lower confidence", "#e6a09a"), ("S_highconf", "shared, highest confidence", C["S"])]):
    e = [cp[n][key] for n in names]; xs = x + (k - 1) * w
    a.bar(xs, [v["est"] for v in e], w, color=col, label=nm, yerr=[[v["est"] - v["lo"] for v in e], [v["hi"] - v["est"] for v in e]], capsize=3, ecolor="#333")
a.set_xticks(x); a.set_xticklabels(pretty, fontsize=9); a.axhline(1, color="gray", lw=1, ls="--"); a.set_ylim(0.9, 1.65); a.legend(loc="upper right", fontsize=9)
a.set_title("C. Compare the called DNA copy with each population's copies\n(same pattern with the deepest African groups, Mbuti and San, as with everyone else)", fontsize=11.5, loc="left")
# D
a = ax[1, 1]; q = o["robustness"]["stageE_gap_by_depth_quartile"]; ks = ["Q1", "Q2", "Q3", "Q4"]
e = [q[k]["gap"] for k in ks]; lo = [q[k]["ci"][0] for k in ks]; hi = [q[k]["ci"][1] for k in ks]
a.bar(range(4), e, 0.65, color=["#bdc3c7", "#bdc3c7", "#e6a09a", C["S"]], yerr=[np.array(e) - np.array(lo), np.array(hi) - np.array(e)], capsize=4, ecolor="#333")
a.axhline(0, color="black", lw=1); a.set_xticks(range(4)); a.set_xticklabels(["Least different\nquarter of regions", "2nd", "3rd", "Most different\nquarter of regions"], fontsize=9.5)
a.set_ylabel("Shortfall of shared-with-Neanderthal DNA\n(more negative = fewer than expected)")
for i, k in enumerate(ks): a.text(i, 0.28, "n=%d regions" % q[k]["n_units"], ha="center", fontsize=9, color="#444")
a.set_ylim(-1.0, 0.5)
a.set_title("D. The 'too few Neanderthal-shared letters' link, %d regions across chr 1-22\n(shortfall sits in the regions where the DNA is most different)" % o["stageE_link"]["n_units"], fontsize=11.5, loc="left")
fig.suptitle("Stage Z3: widening the shared-ghost-stretch check to chr 1-17 (+21,22), with Mbuti and San - UNTESTED HYPOTHESIS", fontsize=14, fontweight="bold", y=0.995)
fig.text(0.5, 0.005, "Open data: TRACE (Zhang et al. 2026, Zenodo 10.5281/zenodo.19685110, CC-BY-4.0); gnomAD HGDP+1000G phased v2 (Koenig 2024; Bergstrom 2020; 1000G 2015). Bars show 95% ranges (resampling whole genome blocks).", ha="center", fontsize=8.5, color="#555")
plt.tight_layout(rect=[0, 0.02, 1, 0.97]); import os; os.makedirs("/workspace/ghost-dna/followup/plots", exist_ok=True); plt.savefig("/workspace/ghost-dna/followup/plots/stageZ3_genomewide_shape.png", dpi=110); print("saved")
