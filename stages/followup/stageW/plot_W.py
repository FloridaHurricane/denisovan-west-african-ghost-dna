import json, re, glob, collections, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = "/workspace/ghost-dna/followup/"; W = F + "stageW/"; J = json.load(open(W + "results/stageW_betascan.json")); BD = W + "scratch/SiewertEA_BetaScores/"
# mini loader for distance-to-nearest-span context
spans = collections.defaultdict(list); anyspans = collections.defaultdict(list)
for f in glob.glob(BD + "TopScoring*.txt"):
    pop = re.search(r"IncX(\w+)\.txt", f).group(1)
    for l in open(f):
        p = l.rstrip("\n").split("\t")
        if len(p) < 7 or not p[1].strip().isdigit(): continue
        s = [int(x) for x in re.findall(r"\d+", p[4])]; anyspans[p[0]].append((min(s), max(s)))
        if pop == "YRI": spans[p[0]].append((min(s), max(s)))
def merged(v):
    v = sorted(v); o = []
    for a, b in v:
        if o and a <= o[-1][1]: o[-1][1] = max(o[-1][1], b)
        else: o.append([a, b])
    return np.array(o)
def dist(M, pos):
    i = np.searchsorted(M[:, 0], pos); d = np.full(len(pos), 1e12)
    for j in (i - 1, i):
        ok = (j >= 0) & (j < len(M)); jj = np.clip(j, 0, len(M) - 1)
        dd = np.where((M[jj, 0] <= pos) & (M[jj, 1] >= pos), 0, np.minimum(np.abs(M[jj, 0] - pos), np.abs(M[jj, 1] - pos))); d = np.where(ok, np.minimum(d, dd), d)
    return d
rng = np.random.default_rng(1)
Y10 = merged(spans["10"]); A10 = merged(anyspans["10"]); Y1 = merged(spans["1"]); A1 = merged(anyspans["1"])
ref = {"10": (Y10, A10), "1": (Y1, A1)}
fig, ax = plt.subplots(2, 3, figsize=(18, 10.3)); plt.subplots_adjust(hspace=0.45, wspace=0.55)
# A: 10-kb windows, YRI hap-span hits
def bars(a, sets, win, title):
    x = np.arange(len(sets)); w = 0.26; lab = []
    for i, (k, nm) in enumerate(sets):
        r = win[k]["YRI|span"]; a.bar(i - w, r["obs"], w, color="#c0392b", label="observed" if i == 0 else None)
        a.bar(i, r["nearby"]["expected"], w, color="#7f8c8d", label="expected, matched nearby windows" if i == 0 else None)
        a.bar(i + w, r["genome"]["expected"], w, color="#bdc3c7", label="expected, matched genome-wide" if i == 0 else None)
        a.text(i - w, r["obs"] + 0.05, "p=%.2f" % r["nearby"]["p_enrich"], fontsize=7, ha="center", rotation=90, va="bottom")
        lab.append("%s\n(n=%d)" % (nm, r["n"]))
    a.set_xticks(x); a.set_xticklabels(lab, fontsize=8); a.set_ylabel("windows overlapping a YRI top-1% balanced haplotype"); a.legend(fontsize=7.5); a.set_title(title, loc="left", fontweight="bold", fontsize=10.5)
bars(ax[0, 0], [("YRI_private_all", "Yoruba\nprivate"), ("YRI_drivers", "Yoruba\ndrivers"), ("YRI_nondriver_private", "Yoruba\nnon-driver"), ("SanMbuti_private_all", "San+Mbuti\nprivate"), ("SanMbuti_drivers", "San+Mbuti\ndrivers")], J["windows"], "A. 10-kb Africa-private windows vs BetaScan")
bars(ax[0, 1], [("YRI_private_all", "Yoruba\nprivate"), ("YRI_drivers", "Yoruba\ndrivers"), ("SanMbuti_private_all", "San+Mbuti\nprivate"), ("SanMbuti_drivers", "San+Mbuti\ndrivers")], J["wide_pm50kb"], "B. Same windows widened to +-50 kb")
# C: distance of the loci to nearest top-1% haplotype
a = ax[0, 2]; items = [("D tract\nchr10:66.42 Mb", "10", J["nearest_YRI_span_to_loci_bp"]["chr10_D_tract_66.424-66.459"][0], J["nearest_any_of_26_pops_bp"]["chr10_D_tract_66.424-66.459"][0]), ("chr10:122.42", "10", J["nearest_YRI_span_to_loci_bp"]["chr10_122.42"][0], J["nearest_any_of_26_pops_bp"]["chr10_122.42"][0]), ("chr1:153.47", "1", J["nearest_YRI_span_to_loci_bp"]["chr1_153.47"][0], J["nearest_any_of_26_pops_bp"]["chr1_153.47"][0])]
x = np.arange(3)
a.bar(x - 0.18, [i[2] / 1e3 for i in items], 0.36, color="#c0392b", label="nearest YRI top-1% haplotype"); a.bar(x + 0.18, [i[3] / 1e3 for i in items], 0.36, color="#2471a3", label="nearest in any of 26 populations")
pos = np.array([int(v) for v in rng.integers(2e6, 1.3e8, 20000)]); dm = {k: np.median(dist(ref[k][0], pos) / 1e3) for k in ref}; da = {k: np.median(dist(ref[k][1], pos) / 1e3) for k in ref}
a.axhline(dm["10"], c="#c0392b", ls=":", lw=1.5, label="typical chr10 position, YRI: %.0f kb" % dm["10"]); a.axhline(da["10"], c="#2471a3", ls=":", lw=1.5, label="typical chr10 position, any pop: %.0f kb" % da["10"]); a.set_yscale("log"); a.set_ylim(10, 6000)
a.set_xticks(x); a.set_xticklabels([i[0] for i in items], fontsize=8.5); a.set_ylabel("distance to nearest balanced haplotype (kb, log)"); a.legend(fontsize=7.5, loc="upper left"); a.set_title("C. Haplotype-D locus and other DEN loci: no BetaScan call", loc="left", fontweight="bold", fontsize=10.5)
# D: shared units
a = ax[1, 0]; keys = [("YRI|span", "YRI"), ("AFR5|span", "5 African pops"), ("EUR5|span", "5 European pops")]; x = np.arange(3); n = J["shared_units"]["n"]
for i, (k, nm) in enumerate(keys):
    r = J["shared_units"][k]; a.bar(i - 0.27, 100 * r["obs"] / n, 0.27, color="#c0392b", label="TRACE shared tracts" if i == 0 else None); a.bar(i, 100 * r["nearby"]["expected"] / n, 0.27, color="#7f8c8d", label="matched nearby" if i == 0 else None); a.bar(i + 0.27, 100 * r["genome"]["expected"] / n, 0.27, color="#bdc3c7", label="matched genome-wide" if i == 0 else None)
    a.text(i - 0.27, 100 * r["obs"] / n + 0.3, "x%.2f\np=%.2f" % (r["nearby"]["fold"], r["nearby"]["p_enrich"]), fontsize=7.5, ha="center")
a.set_xticks(x); a.set_xticklabels([k[1] for k in keys]); a.set_ylabel("% of the 514 shared tracts overlapping a top-1% haplotype"); a.legend(fontsize=8); a.set_ylim(0, 15); a.set_title("D. All-human shared TRACE tracts vs BetaScan", loc="left", fontweight="bold", fontsize=10.5)
# E: Stage E gap
a = ax[1, 1]; rows = []
for k, nm in (("YRI|span", "YRI"), ("AFR5|span", "5 African pops")):
    g = J["stageE_gap"][k]
    for lab, nm2, c in (("all", "all 514 units", "#7f8c8d"), ("excluding_hits", "excluding BetaScan-hit units", "#c0392b"), ("hit_units_only", "BetaScan-hit units only", "#2471a3")): rows.append((nm.replace("5 African pops", "AFR5") + ": " + nm2.replace("excluding BetaScan-hit units", "excl. hit units").replace("BetaScan-hit units only", "hit units only"), g[lab]["gap"], g[lab]["ci"], c, g[lab]["n_units"]))
    rows.append((nm + ": min-pop post>=0.95, excl.", g["minpop>=0.95_excluding_hits"]["gap"], g["minpop>=0.95_excluding_hits"]["ci"], "#8e44ad", g["minpop>=0.95_excluding_hits"]["n_units"]))
for i, (nm, v, ci, c, n_) in enumerate(rows): a.barh(i, v, color=c); a.errorbar(v, i, xerr=[[v - ci[0]], [ci[1] - v]], c="k", capsize=3); a.text(0.03, i, "n=%d" % n_, va="center", fontsize=7.5)
a.set_yticks(range(len(rows))); a.set_yticklabels([r[0] for r in rows], fontsize=7.5); a.invert_yaxis(); a.axvline(0, c="k", lw=0.8); a.set_xlabel("Stage E gap: shared tracts minus matched controls (excess of high-frequency alleles)"); a.set_title("E. Stage E depletion gap with and without BetaScan windows", loc="left", fontweight="bold", fontsize=10.5)
# F: Stage U gradient
a = ax[1, 2]; g = J["stageU_gradient"]["AFR5"]; labs = ["<=0.97", "0.98", ">=0.99"]
for sub, c, off in (("all", "#7f8c8d", -0.06), ("excluding_hits", "#c0392b", 0.06)):
    v = [g[sub][l][0] for l in labs]; lo = [g[sub][l][2][0] for l in labs]; hi = [g[sub][l][2][1] for l in labs]
    a.errorbar(np.arange(3) + off, v, yerr=[np.array(v) - lo, np.array(hi) - v], marker="o", c=c, capsize=3, label="all S tracts (n=230)" if sub == "all" else "excluding BetaScan-hit tracts (n=%d)" % (g["n"] - g["n_tracts_hit"]))
a.set_xticks(range(3)); a.set_xticklabels(["low", "middle", "high"]); a.set_xlabel("TRACE posterior (<=0.97 / 0.98 / >=0.99)"); a.set_ylabel("R = depth inside / flanks"); a.legend(fontsize=8); a.set_title("F. Stage U depth gradient (only 1 of 230 tracts is a hit)", loc="left", fontweight="bold", fontsize=10.5)
fig.suptitle("Stage W: BetaScan top-1% balancing-selection overlap (Siewert & Voight 2017; untested hypothesis work)", fontsize=12, y=0.95)
fig.savefig(F + "plots/stageW_betascan.png", dpi=105, bbox_inches="tight"); print("saved", dm, da)
