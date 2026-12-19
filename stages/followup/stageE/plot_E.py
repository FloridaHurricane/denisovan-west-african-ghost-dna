import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
E = "/workspace/ghost-dna/followup/stageE/results/"; D = "/workspace/ghost-dna/followup/stageD/results/"
R = json.load(open(E + "stageE_real.json")); SD = json.load(open(D + "stageD_sim.json")); MX = json.load(open(D + "stageD_mixture.json"))
T = R["tiers"]["M1"]["strata"]
# implied contamination pi from the stage D mixture curves (mean over the 4 curves); crude: sim and real excess scales differ
pis = np.array([r[0] for r in list(MX.values())[0]]); gaps = np.mean([[r[1] for r in c] for c in MX.values()], 0)
def implied_pi(g): return float(np.interp(-g, -gaps, pis)) if g < gaps[0] and g > gaps[-1] else (0.0 if g >= gaps[0] else 1.0)
pred = {}
for m in ("A_T830_f0.01", "A_T830_f0.01_adm120", "B_Y625f0.005_A830f0.005"):
    pred[m] = {v: {"any": SD[m][v]["LIT"]["any"].get("diff_matched"), "f5": SD[m][v]["LIT"]["f5"].get("diff_matched")} for v in ("truth", "span", "span100kb", "span_rec70")}
out = {"proxy_prediction_all_human_gap": pred, "mixture_curve": {"pi": pis.tolist(), "gap": gaps.round(3).tolist()}}
imp = {}
for nm, c in T.items():
    imp[nm] = dict(gap=c["gap"], implied_pi=round(implied_pi(c["gap"]), 2), implied_pi_if_ci_hi=round(implied_pi(c["gap_ci"][1]), 2), implied_pi_if_ci_lo=round(implied_pi(c["gap_ci"][0]), 2))
out["implied_contamination"] = imp; json.dump(out, open(E + "stageE_vs_stageD.json", "w"), indent=1)
for nm in ("all", "post_mean_low", "post_mean_mid", "post_mean_high", "post_minpop_ge0.95", "strict_all3_aboveMedian"): print(nm, imp[nm])
print(json.dumps(pred["A_T830_f0.01"]), json.dumps(pred["B_Y625f0.005_A830f0.005"]))
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
a = ax[0]; names = ["post_mean_low", "post_mean_mid", "post_mean_high", "post_minpop_low", "post_minpop_mid", "post_minpop_high", "len_mean_low", "len_mean_mid", "len_mean_high", "n_minpop_low", "n_minpop_mid", "n_minpop_high"]
cols = ["C0"] * 3 + ["C1"] * 3 + ["C2"] * 3 + ["C3"] * 3; ys = np.arange(len(names))[::-1]
for y, n, c in zip(ys, names, cols):
    t = T[n]; a.errorbar(t["gap"], y, xerr=[[t["gap"] - t["gap_ci"][0]], [t["gap_ci"][1] - t["gap"]]], fmt="o", color=c, capsize=3)
a.axvline(0, color="gray", ls=":"); a.axvspan(-0.37, -0.04, color="crimson", alpha=0.12); a.axvline(-0.21, color="crimson", label="stage B all-S gap -0.21")
a.set_yticks(ys); a.set_yticklabels([n.replace("_", " ") for n in names], fontsize=8); a.set_xlabel("excess: shared minus matched controls (95% CI)"); a.legend(fontsize=7, loc="lower right")
a.set_title("Gap by TRACE confidence tertile (low/mid/high)\nno shrinkage toward 0 in high-confidence tracts")
a = ax[1]; nm2 = ["all", "post_mean_lt0.97", "post_mean_ge0.97", "post_minpop_lt0.95", "post_minpop_ge0.95", "not_strict", "strict_all3_aboveMedian"]
for i, n in enumerate(nm2):
    t = T[n]; a.errorbar(i, t["gap"], yerr=[[t["gap"] - t["gap_ci"][0]], [t["gap_ci"][1] - t["gap"]]], fmt="s", color="k" if n == "all" else "C0", capsize=3)
a.axhline(0, color="gray", ls=":"); a.set_xticks(range(len(nm2))); a.set_xticklabels([n.replace("_", "\n") for n in nm2], fontsize=6.5)
for i, (m, c) in enumerate((("A_T830_f0.01", "C2"), ("B_Y625f0.005_A830f0.005", "C1"))):
    a.plot([1, 2, 3, 4, 5], [pred[m]["span100kb"]["any"]] * 5, color=c, ls="--", lw=1, label="stage D proxy, all-human ghost (long tracts): %+.2f" % pred[m]["span100kb"]["any"])
a.set_ylabel("gap (95% CI)"); a.set_title("Threshold strata vs stage D proxy prediction"); a.legend(fontsize=6.5); a.set_ylim(-0.9, 1.2)
a = ax[2]; a.plot(pis, gaps, "k-", label="stage D mixture curve (all-human + false calls)")
for n, c in (("all", "k"), ("post_mean_low", "C0"), ("post_mean_mid", "C1"), ("post_mean_high", "C2")):
    g = T[n]["gap"]; a.errorbar(imp[n]["implied_pi"], g, yerr=[[g - T[n]["gap_ci"][0]], [T[n]["gap_ci"][1] - g]], fmt="o", color=c, capsize=3, label=n)
a.axhline(0, color="gray", ls=":"); a.set_xlabel("fraction of called shared DNA that is NOT true all-human ghost"); a.set_ylabel("gap"); a.legend(fontsize=7)
a.set_title("Implied contamination does not fall with posterior\n(crude: sim and real excess scales differ)")
fig.suptitle("Stage E (untested hypothesis): shared-tract depletion by TRACE confidence. Real data 24.8 Mb of shared_all6, 514 units; controls re-matched from 60 Mb pool, K=10", fontsize=9)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageE_confidence_strata.png", dpi=130)
