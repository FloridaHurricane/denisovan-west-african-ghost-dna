import json, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = "/workspace/ghost-dna/followup/stageE2/results/"; D = "/workspace/ghost-dna/followup/stageD/results/"
R = json.load(open(O + "stageE2_age_gaps.json")); T = R["tiers"]["M1"]; MX = json.load(open(D + "stageD_mixture.json"))
pis = np.array([r[0] for r in list(MX.values())[0]]); gaps = np.mean([[r[1] for r in c] for c in MX.values()], 0)
def ipi(g): return float(np.interp(-g, -gaps, pis)) if gaps[-1] < g < gaps[0] else (0.0 if g >= gaps[0] else 1.0)
imp = {n: {"gap": T[n]["gap"], "implied_pi": round(ipi(T[n]["gap"]), 2), "pi_if_ci_hi": round(ipi(T[n]["gap_ci"][1]), 2), "pi_if_ci_lo": round(ipi(T[n]["gap_ci"][0]), 2)} for n in T}
json.dump(imp, open(O + "stageE2_implied_contamination.json", "w"), indent=1)
for n in ("age_score_young", "age_score_mid", "age_score_old", "all"): print(n, imp[n])
fig, ax = plt.subplots(1, 3, figsize=(16, 5))
a = ax[0]; names = ["age_score_young", "age_score_mid", "age_score_old", "z_oldfreq_young", "z_oldfreq_mid", "z_oldfreq_old", "bigunits_age_young", "bigunits_age_mid", "bigunits_age_old", "age_score_youngerHalf", "age_score_olderHalf"]
cols = ["C0"] * 3 + ["C1"] * 3 + ["C2"] * 3 + ["C3"] * 2; ys = np.arange(len(names))[::-1]
for y, n, c in zip(ys, names, cols):
    t = T[n]; a.errorbar(t["gap"], y, xerr=[[t["gap"] - t["gap_ci"][0]], [t["gap_ci"][1] - t["gap"]]], fmt="o", color=c, capsize=3)
a.axvline(0, color="gray", ls=":"); a.axvline(-0.21, color="crimson", label="stage B all-S gap -0.21"); a.set_yticks(ys); a.set_yticklabels([n.replace("_", " ") for n in names], fontsize=8)
a.set_xlabel("excess: shared minus matched controls (95% CI)"); a.legend(fontsize=7, loc="lower left"); a.set_title("Gap by GEVA-based branch-age proxy (young / mid / old)\ngap does not move toward 0 in old tracts")
a = ax[1]
S = json.load(open(O + "stageE2_validity.json")); labs = ["S shared tracts", "random pool"]
a.bar([0, 1], [S["S_frac_ge15000"], S["P_frac_ge15000"]], color=["C0", "gray"], width=0.4, label="variants dated >= 15,000 gen")
a.bar([0.45, 1.45], [S["S_frac_oldfreq"], S["P_frac_oldfreq"]], color=["C1", "darkgray"], width=0.4, label="old for their frequency (>3x expected age)")
a.set_xticks([0.22, 1.22]); a.set_xticklabels(labs); a.set_ylabel("fraction of GEVA-dated variants"); a.legend(fontsize=7); a.set_title("Proxy sanity check: shared tracts are NOT clearly older\nthan the pool (weak proxy)")
a = ax[2]; a.plot(pis, gaps, "k-", label="stage D mixture curve (all-human + false calls)")
for n, c in (("age_score_young", "C0"), ("age_score_mid", "C1"), ("age_score_old", "C2"), ("all", "k")):
    g = T[n]["gap"]; a.errorbar(imp[n]["implied_pi"], g, yerr=[[g - T[n]["gap_ci"][0]], [T[n]["gap_ci"][1] - g]], fmt="o", color=c, capsize=3, label=n)
a.axhline(0, color="gray", ls=":"); a.set_xlabel("fraction of called shared DNA that is NOT true all-human ghost"); a.set_ylabel("gap"); a.legend(fontsize=7); a.set_title("Implied contamination rises, not falls, with age\n(contamination model predicts the opposite)")
fig.suptitle("Stage E2 (untested hypothesis): shared-tract depletion by branch-age proxy from GEVA allele ages (Albers & McVean 2020); 514 units, 24.8 Mb", fontsize=9)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageE_branch_age.png", dpi=130)
