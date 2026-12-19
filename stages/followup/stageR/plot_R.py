import json, math, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "/workspace/ghost-dna/followup/stageR/results/"; A = json.load(open(R + "annot_drivers.json")); N = json.load(open(R + "stageR_concentration_null.json"))
fig, ax = plt.subplots(2, 2, figsize=(15, 11)); a = ax[0, 0]; W = A["windows"]; y = np.arange(len(W))[::-1]
lab = ["chr%s:%.2f %s" % (w["ch"], w["s0"] / 1e6, (",".join(w["genes_50kb"][:2]) or "(%s %d kb)" % (w["nearest"][0][0], w["nearest"][0][1] // 1000)) if w.get("nearest") else "") for w in W]
for k, (lb, c) in enumerate((("Ghost", "#7f7f7f"), ("DEN", "#d62728"), ("NEA", "#1f77b4"))):
    a.barh(y + (k - 1) * .27, [w["trace"]["wafr"].get(lb, 0) for w in W], height=.27, color=c, label="TRACE %s label, Yoruba haplotypes (of 216)" % lb)
for yy, w in zip(y, W):
    a.text(16, yy, "rec %.2f | D&S YRI %s%s" % (w["recomb_decode_cM_Mb"], w["ds2020_YRI_freq"], " | TRACE YRI-only" if any(v for k_, v in w["trace_sets"].items() if "yri_only" in k_) else ""), fontsize=6.5, va="center")
a.set_yticks(y); a.set_yticklabels(lab, fontsize=7); a.set_xlim(0, 30); a.set_xlabel("haplotypes with a TRACE segment label over the window"); a.legend(fontsize=7, loc="lower right"); a.set_title("(a) The 17 driver windows (16 loci): genes, TRACE labels, recombination (cM/Mb), D&S 2020 ArchIE frequency", fontsize=9)
cols = {"A1_Ragsdale2023_merger__d0_h0": "#1f77b4", "COUS__d5_h3": "#d62728", "COUS__d0_h0": "#ff7f0e"}; names = {"A1_Ragsdale2023_merger__d0_h0": "Ragsdale 2023", "COUS__d5_h3": "Cousins-like + 5% Den / 3% NEA", "COUS__d0_h0": "Cousins-like"}
OBS = {"150": (0.626, 12), "87": (0.829, 10)}
for j, n in enumerate(("150", "87")):
    a = ax[1, j]; bins = np.linspace(0, 1, 21)
    for cf, c in cols.items():
        h = N[cf][n]["hist_share_big"]
        if h and sum(h) >= 5: a.step(bins[:-1], np.array(h) / sum(h), where="post", color=c, lw=1.8, label="%s, subsets with chance dA >= 0.20 (n=%d)" % (names[cf], N[cf][n]["n_dA_ge_0p20"]))
        ha = np.array(N[cf][n]["hist_share_all"]); a.step(bins[:-1], ha / ha.sum(), where="post", color=c, lw=.8, ls=":", alpha=.7)
    a.axvline(OBS[n][0], color="k", lw=2, label="real (%s): %.2f" % ("Yoruba" if n == "150" else "San+Mbuti", OBS[n][0])); a.set_xlabel("share of the positive Vin-Den signal held by the top 10 windows (dotted: all subsets)"); a.set_ylabel("fraction of simulated subsets"); a.legend(fontsize=7)
    a.set_title("(%s) Concentration null, %s windows" % ("cd"[j], n), fontsize=10)
a = ax[0, 1]
for k_, (cf, c) in enumerate(cols.items()):
    for j, n in enumerate(("150", "87")):
        h = N[cf][n]["hist_k_big"]
        if h and sum(h) >= 5:
            h = np.array(h, float); a.plot(np.arange(len(h)), h / h.sum(), "-o" if n == "150" else "--s", color=c, ms=3, label="%s, %s windows (chance dA >= 0.20, n=%d)" % (names[cf], n, N[cf][n]["n_dA_ge_0p20"]))
a.axvline(12, color="k", lw=2); a.axvline(10, color="k", lw=2, ls="--"); a.text(12.3, a.get_ylim()[1] * .9, "real Yoruba 12", fontsize=8); a.text(10.3, a.get_ylim()[1] * .8, "real San+Mbuti 10", fontsize=8)
a.set_xlabel("windows-to-zero breakdown point (top contributors dropped until dA <= 0)"); a.set_ylabel("fraction of subsets"); a.legend(fontsize=7); a.set_title("(b) Breakdown point when a single-ghost-group model throws up a chance excess", fontsize=10)
fig.suptitle("Stage R - who are the driver loci, and is 'a few loci' unusual? (UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, .96]); fig.savefig("/workspace/ghost-dna/followup/plots/stageR_drivers.png", dpi=100)
