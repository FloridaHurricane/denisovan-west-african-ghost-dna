# Stage K plot (UNTESTED-HYPOTHESIS WORK)
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
K = "/workspace/ghost-dna/followup/stageK/results/"
g = json.load(open(K + "stageK_gap_hmmix_denisova.json")); p = json.load(open(K + "stageK_polarity_denisova.json"))
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
a = ax[0, 0]; keys = [("unfiltered_all_derived", "all derived\n(unfiltered)"), ("vindija_filtered_AFR", "Vindija-\nderived"), ("denisova_filtered", "Denisova-\nderived"),
                      ("denisova_and_vindija", "both\nderived"), ("denisova_only_not_vindija", "Denisova-only\n(not Vindija)")]
for j, cv in enumerate(("vindija_cov", "denisova_cov")):
    v = [g["gaps"]["%s|%s" % (k, cv)] for k, _ in keys]; x = np.arange(len(keys)) + (j - 0.5) * 0.35
    a.errorbar(x, [t["gap"] for t in v], yerr=[[t["gap"] - t["ci"][0] for t in v], [t["ci"][1] - t["gap"] for t in v]], fmt="o", capsize=3, label="controls matched on " + cv.split("_")[0] + " covariates")
a.axhline(0, color="k", lw=.8); a.set_xticks(range(len(keys))); a.set_xticklabels([l for _, l in keys], fontsize=8); a.legend(fontsize=7)
a.set_ylabel("high-freq excess gap (TRACE shared_all6 - controls)"); a.set_title("(a) D&S-style gap, AFR frequencies, by archaic filter")
sets = ["TRACE_shared_all6", "scan_shared", "scan_private", "private_panAfrican"]; lab = ["TRACE\nshared_all6", "scan\nshared", "scan\nAfrica-private", "private\npan-African"]
for col, (stat, ci, yl) in enumerate((("A", "A_ci95", "A = (N_out-N_in)/(N_out+N_in)"), ("Nout_NH", "NoutNH_ci95", "N_out / N_H"))):
    a = ax[1, col]
    for j, r in enumerate(("vin", "den")):
        v = [p["real"][s][r] for s in sets]; x = np.arange(len(sets)) + (j - 0.5) * 0.3
        a.errorbar(x, [t[stat] for t in v], yerr=[[t[stat] - t[ci][0] for t in v], [t[ci][1] - t[stat] for t in v]], fmt="o" if r == "vin" else "s", capsize=3, label={"vin": "Vindija (Neanderthal)", "den": "Altai Denisovan"}[r])
    for m, c in zip(p["sims"], ("grey", "C2", "C3", "C4")):
        a.hlines([p["sims"][m]["private"]["den"][stat]], 1.6, 3.4, colors=c, linestyles=":", lw=1.2, label="sim %s private (Den)" % m.split("_")[0])
        a.hlines([p["sims"][m]["shared"]["den"][stat]], -0.4, 1.4, colors=c, linestyles="--", lw=1.0)
    a.set_xticks(range(len(sets))); a.set_xticklabels(lab, fontsize=8); a.set_ylabel(yl); a.legend(fontsize=6); a.set_title("(b) stage I polarity, q50 windows; 1-Mb jackknife 95% CI")
a = ax[0, 1]; h = g["hmmix_denisova"]["NA"]; cl = ["0_haps", "1-2_haps", "3-5_haps", ">=6_haps"]
a.plot(range(4), [100 * h[c]["den_derived_share_all"] for c in cl], "o-", label="all derived variants")
a2 = a.twinx(); a2.plot(range(4), [100 * h[c]["den_derived_share_africa_only"] for c in cl], "s--", color="C3", label="Africa-only derived variants (right axis)")
a.set_xticks(range(4)); a.set_xticklabels(["0", "1-2", "3-5", ">=6"]); a.set_xlabel("hmmix (NA outgroup) calls covering the 1-kb bin, of 40 haplotypes")
a.set_ylabel("% carrying Denisova-derived allele"); a2.set_ylabel("% (Africa-only)", color="C3"); a.legend(loc="upper left", fontsize=7); a2.legend(loc="lower right", fontsize=7)
a.set_title("(c) Denisova allele sharing vs hmmix call density (chr15/16/20/21)")
fig.suptitle("Stage K - Altai Denisovan as archaic reference. UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage", fontsize=10)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageK_denisova.png", dpi=110); print("ok")
