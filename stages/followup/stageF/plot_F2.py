import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = "/workspace/ghost-dna/followup/"; A = json.load(open(F + "stageF/results/stageF_modelfit.json")); B = json.load(open(F + "stageF/results/stageF2_two_source.json")); M = json.load(open(F + "stageF/results/stageF2_mixture.json"))
J = {**{k: v for k, v in A.items() if k != "observed_stageE"}, **{k: v for k, v in B.items() if k in ("D3_A830f0.005_Y625f0.2", "D4_A830f0.0025_Y625f0.11", "C2_A830_f0.005")}}
col = {"A": "#7b3294", "N": "#888888", "B": "#d7191c", "C": "#2c7bb6", "D": "#1a9641"}
fig, ax = plt.subplots(1, 2, figsize=(14, 6))
a = ax[0]
for m, v in J.items():
    s = v["shared"]; L = s.get("LIT", {}).get("all")
    if not L or L["ci95"][0] is None: continue
    f = 100 * s["shared_frac"]; g = L["gap"]; lo, hi = L["ci95"]; new = m.startswith(("D3", "D4", "C2"))
    a.errorbar(f, g, yerr=[[g - lo], [hi - g]], fmt="D" if new else "o", color=col[m[0]], capsize=3, mfc="white" if new else col[m[0]])
    a.annotate(m.split("_")[0] + (" (new)" if new else ""), (f, g), textcoords="offset points", xytext=(5, 4), fontsize=8)
a.errorbar(0.86, -0.24, yerr=[[0.16], [0.19]], fmt="*", ms=16, color="orange", capsize=4); a.annotate("observed", (0.86, -0.24), xytext=(6, -12), textcoords="offset points", color="darkorange")
a.set_xscale("log"); a.axhline(0, color="k", lw=.6); a.set_ylim(-2, 3.5); a.set_xlabel("% of genome called shared (log)"); a.set_ylabel("gap (LIT errors), 95% CI")
a.set_title("Gap vs size of the shared set: no model sits near the observed star")
a = ax[1]
for gm, c in (("C_A830_f0.01", "#2c7bb6"), ("C2_A830_f0.005", "#5e3c99")):
    cv = M[gm]["curve"]; pi = [x["pi"] for x in cv]; g = [x["gap"] for x in cv]; lo = [x["ci"][0] for x in cv]; hi = [x["ci"][1] for x in cv]
    a.plot(pi, g, "-o", color=c, ms=3, label="all-human ghost %s + N_base-type false calls" % gm.split("_")[-1]); a.fill_between(pi, lo, hi, color=c, alpha=.15)
a.axhspan(-0.40, -0.05, color="orange", alpha=.25); a.axhline(-0.24, color="orange"); a.axhline(0, color="k", lw=.6)
ax2 = a.twiny(); ax2.set_xlim(a.get_xlim()); t = [0, .2, .4, .6, .8, 1.0]; ax2.set_xticks(t); ax2.set_xticklabels(["x%.0f" % (p * 0.009 / M["N_base_shared_frac"]) for p in t]); ax2.set_xlabel("false-call rate needed, relative to the no-ghost proxy rate")
a.set_xlabel("share of the 0.9% shared set that is false / structure-driven calls (pi)"); a.set_ylabel("gap"); a.legend(fontsize=8, loc="upper right"); a.set_title("Mixture at a fixed 0.9% shared fraction", pad=30)
fig.suptitle("Stage F2 (UNTESTED HYPOTHESIS): two-source variants and the ghost + false-call mixture", fontsize=12); plt.tight_layout(); plt.savefig(F + "plots/stageF2_two_source.png", dpi=130); print("saved")
