import json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
H = "/workspace/ghost-dna/followup/"; A = json.load(open(H + "stageH/results/stageH4_argsim.json")); MAIN = sys.argv[1] if len(sys.argv) > 1 else "v6"
MODELS = [("N_base", "no ghost (N_base)"), ("C_A830_f0.01", "all-human ghost 1% at 830 ka (C)"), ("A1_Ragsdale2023_merger", "Ragsdale 2023 structured stem (A1)")]
VARS = ["inf", "sm40", "sm60", "sm90", "sm120", "sm150"]; LABS = ["tl", "v6", "v9", "v12", "v17"]
fig, ax = plt.subplots(1, 4, figsize=(22, 5.8))
for i, (m, title) in enumerate(MODELS):
    a = ax[i]; v = A[m]
    for lab, alpha in ((MAIN, 1.0), ("tl", 0.35)):
        for mode, ls, c in (("arch_LIT", "-", "#c0392b"), ("unf_E0", "--", "#2c7bb6")):
            xs, ys, lo, hi = [], [], [], []
            for var in VARS:
                r = v[var + "_" + lab]
                if r["units"] < 15 or r[mode]["ci"][0] is None: continue
                xs.append(r["shared_frac_pct"]); ys.append(r[mode]["gap"]); lo.append(r[mode]["gap"] - r[mode]["ci"][0]); hi.append(r[mode]["ci"][1] - r[mode]["gap"])
            o = np.argsort(xs); xs, ys, lo, hi = [list(np.array(z)[o]) for z in (xs, ys, lo, hi)]
            a.errorbar(xs, ys, yerr=[lo, hi], fmt="o" + ls, color=c, alpha=alpha, capsize=3, label=("%s, label %s" % ("WITH filter" if mode == "arch_LIT" else "WITHOUT filter", "Vindija-sharing " + MAIN if lab == MAIN else "true record")))
        t = v["true_" + lab]
        if lab == MAIN and t["units"] >= 15: a.plot([t["shared_frac_pct"]], [t["arch_LIT"]["gap"]], "*", ms=13, color="k", label="true-tree caller, with filter")
    a.plot([0.86], [-0.24], "s", ms=10, color="#c0392b", mec="k", label="observed with filter (-0.24)"); a.plot([0.86], [-0.05], "D", ms=9, color="#2c7bb6", mec="k", label="observed without filter (-0.05)")
    a.axhline(0, color="k", lw=.6); a.set_xscale("log"); a.set_xlabel("% genome called shared (inferred-ARG caller; threshold sweep)"); a.set_title(title + "\n20 reps x 80 Mb", fontsize=10); a.set_ylim(-1.3, 1.3)
    if i == 0: a.set_ylabel("gap, 95% CI (bootstrap over reps)"); a.legend(fontsize=7, loc="upper left")
a = ax[3]; w = 0.15
for j, lab in enumerate(LABS):
    for i, (m, _) in enumerate(MODELS):
        r = A[m]["sm60_" + lab]; g = r["filter_effect_LIT"]["gap"]; lo, hi = r["filter_effect_LIT"]["ci"]
        if lo is None: continue
        a.errorbar(i + (j - 2) * w, g, yerr=[[g - lo], [hi - g]], fmt="o", color=plt.cm.viridis(j / 4), capsize=2, label=lab if i == 0 else None)
a.axhline(-0.19, color="orange", ls="--", label="observed -0.24 - (-0.05) = -0.19"); a.axhline(0, color="k", lw=.6)
a.set_xticks(range(3)); a.set_xticklabels(["N_base", "C", "A1 stem"]); a.set_ylabel("filter effect = gap with filter - gap without (LIT errors)")
a.set_title("Filter effect at span60k by NEA label\n(tl = true record; vX = Vindija coalescence < X,000 gen)", fontsize=10); a.legend(fontsize=7)
fig.suptitle("Stage H4 (UNTESTED HYPOTHESIS): inferred-ARG sims with an explicit Neanderthal (Vindija) lineage in inference and labelling", fontsize=12)
plt.tight_layout(); plt.savefig(H + "plots/stageH4_neanderthal_label.png", dpi=120); print("saved")
