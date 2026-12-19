import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = "/workspace/ghost-dna/followup/"; J = json.load(open(F + "stageF/results/stageF_modelfit.json")); O = J["observed_stageE"]
M = [m for m in J if m != "observed_stageE"]
lab = {"A1_Ragsdale2023_merger": "A1 Ragsdale 2023\nmerger (no ghost)", "A2_Ragsdale2023_contmig": "A2 Ragsdale 2023\ncont. migration", "B1_Y625_f0.01": "B1 W-Afr ghost\n1%",
       "B2_DS2020_f0.11": "B2 W-Afr ghost\n11% (D&S-like)", "C_A830_f0.01": "C all-human\nghost 1%", "D1_A830f0.005_Y625f0.005": "D1 both\n0.5%+0.5%", "D2_A830f0.01_Y625f0.11": "D2 both\n1%+11%", "N_base": "N Gravel 2011\nno ghost"}
order = [m for m in ["A1_Ragsdale2023_merger", "A2_Ragsdale2023_contmig", "N_base", "B1_Y625_f0.01", "B2_DS2020_f0.11", "C_A830_f0.01", "D1_A830f0.005_Y625f0.005", "D2_A830f0.01_Y625f0.11"] if m in M]
col = {"A": "#7b3294", "N": "#888888", "B": "#d7191c", "C": "#2c7bb6", "D": "#1a9641"}
fig, ax = plt.subplots(1, 3, figsize=(17, 6.2))
def ci(d): return d["gap"], (d["ci95"][0] if d["ci95"][0] is not None else np.nan), (d["ci95"][1] if d["ci95"][1] is not None else np.nan)
a = ax[0]
for i, m in enumerate(order):
    L = J[m]["shared"].get("LIT", {})
    if "all" not in L: continue
    g, lo, hi = ci(L["all"]); a.errorbar(i, g, yerr=[[g - lo], [hi - g]] if np.isfinite(lo) else None, fmt="o", color=col[m[0]], capsize=4)
    a.text(i, -2.4, "units=%d\n%.0f%% reps empty" % (L["all"]["n_units"], 100 * J[m]["shared"]["frac_reps_zero_units"]), ha="center", fontsize=6.5)
a.axhspan(O["all"][1], O["all"][2], color="orange", alpha=.25); a.axhline(O["all"][0], color="orange", label="observed (stage E) -0.24")
a.axhline(0, color="k", lw=.6); a.set_xticks(range(len(order))); a.set_xticklabels([lab[m] for m in order], fontsize=7, rotation=35, ha="right"); a.set_ylim(-2.7, 2.5)
a.set_ylabel("gap = excess(shared calls) - excess(matched controls), LIT errors"); a.set_title("All shared units (95% CI, bootstrap over replicates)"); a.legend(fontsize=8, loc="upper left")
a = ax[1]; w = .25
for i, m in enumerate(order):
    L = J[m]["shared"].get("LIT", {})
    for j, (s, mk) in enumerate((("old_low", "v"), ("old_high", "^"), ("conf_high", "s"))):
        if s not in L: continue
        g, lo, hi = ci(L[s]); a.errorbar(i + (j - 1) * w, g, yerr=[[g - lo], [hi - g]] if np.isfinite(lo) else None, fmt=mk, color=col[m[0]], capsize=2, ms=6, alpha=.9)
for y, c, t in ((O["old"][0], "brown", "obs old third -0.39"), (O["young"][0], "tan", "obs young third -0.09"), (O["conf_high"][0], "orange", "obs high-confidence -0.37")):
    a.axhline(y, color=c, ls="--", lw=1, label=t)
a.axhline(0, color="k", lw=.6); a.set_xticks(range(len(order))); a.set_xticklabels([lab[m] for m in order], fontsize=7); a.set_ylim(-2.5, 2.8)
a.set_title("Strata: v young third, ^ old third (branch top time),\n s long-branch (confidence proxy) third"); a.legend(fontsize=7, loc="upper left")
a = ax[2]
for i, m in enumerate(order):
    a.bar(i, 100 * J[m]["shared"].get("shared_frac", 0), color=col[m[0]])
a.axhline(100 * 24.8 / 2881, color="orange", label="observed TRACE shared set 0.86% of autosomes\n(6-population definition; not strictly comparable)")
a.set_yscale("log"); a.set_ylabel("% of simulated genome in called shared tracts"); a.set_xticks(range(len(order))); a.set_xticklabels([lab[m] for m in order], fontsize=7); a.legend(fontsize=7)
a.set_title("How much 'shared' sequence each model makes")
fig.suptitle("Stage F (UNTESTED HYPOTHESIS): which model reproduces a negative shared-tract gap? msprime + TRACE-like caller proxy, YRI 50 / CEU 25 / CHB 25", fontsize=11)
plt.tight_layout(); plt.savefig(F + "plots/stageF_model_fit.png", dpi=130); print("saved")
