import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = "/workspace/ghost-dna/followup/stageB/results/"
R = json.load(open(B + "stageB_real.json")); S3 = json.load(open(B + "stageB_real_K3.json")); SIM = json.load(open(B + "stageB_sim.json"))
fig, ax = plt.subplots(1, 4, figsize=(22, 5.2))
names = list(R["tiers"]); lab = ["length only\n(genome-wide)", "+recomb, mappability,\ngenealogy proxies", "+Vindija-sharing\ndensity", "local flanks\n(length)", "local flanks\n+covariates"]
a = ax[0]; a.errorbar([-1], [R["S_excess"]], yerr=[[R["S_excess"] - R["S_excess_ci"][0]], [R["S_excess_ci"][1] - R["S_excess"]]], fmt="o", color="crimson", capsize=4)
for i, n in enumerate(names):
    t = R["tiers"][n]; a.errorbar([i], [t["ctrl_excess"]], yerr=[[t["ctrl_excess"] - t["ctrl_ci"][0]], [t["ctrl_ci"][1] - t["ctrl_excess"]]], fmt="s", color="steelblue", capsize=4)
a.set_xticks(range(-1, 5)); a.set_xticklabels(["TRACE all-human\ntracts (24.8 Mb)"] + lab, fontsize=7); a.set_ylabel("YRI high-frequency excess"); a.set_title("Shared tracts vs matched controls (10 per tract)")
a = ax[1]
for i, n in enumerate(names):
    for j, (RR, mk) in enumerate(((R, "o"), (S3, "^"))):
        t = RR["tiers"][n]; a.errorbar([i + 0.15 * j], [t["diff"]], yerr=[[t["diff"] - t["diff_ci"][0]], [t["diff_ci"][1] - t["diff"]]], fmt=mk, color="k" if j == 0 else "gray", capsize=3)
a.axhline(0, color="gray", ls=":"); a.set_xticks(range(5)); a.set_xticklabels(lab, fontsize=7); a.set_ylabel("shared minus matched control (95% CI)"); a.set_title("Observed contrast (o: 10 controls, ^: 3 controls)")
a = ax[2]; ms = [m for m in SIM if SIM[m]["E0"]["shared_frac"] > 0.005]
for j, sc in enumerate(("E0", "LIT")):
    v = [SIM[m][sc]["diff"] for m in ms]; lo = [SIM[m][sc]["diff"] - SIM[m][sc]["diff_ci"][0] for m in ms]; hi = [SIM[m][sc]["diff_ci"][1] - SIM[m][sc]["diff"] for m in ms]
    a.errorbar(np.arange(len(ms)) + 0.2 * j, v, yerr=[lo, hi], fmt="o", label="simulated, " + ("no error" if sc == "E0" else "1% / 0.6% error"), capsize=3)
t = R["tiers"]["M1_length+recomb+mappability+genealogy"]
a.errorbar([len(ms)], [t["diff"]], yerr=[[t["diff"] - t["diff_ci"][0]], [t["diff_ci"][1] - t["diff"]]], fmt="D", color="crimson", label="observed (matched)", capsize=3)
a.axhline(0, color="gray", ls=":"); a.set_xticks(range(len(ms) + 1)); a.set_xticklabels(ms + ["observed"], rotation=30, fontsize=7); a.legend(fontsize=7)
a.set_ylabel("excess inside shared minus outside"); a.set_title("All-human ghost predicts a HIGHER excess inside")
a = ax[3]
for n, c in (("YRI_poly_density", "tab:green"), ("Vindija_sharing_density", "tab:purple"), ("recomb_rate", "tab:orange"), ("callable_frac", "tab:brown")):
    a.plot(range(1, 6), [q["excess"] for q in R["pool_quintiles"][n]], "o-", color=c, label=n)
a.axhline(R["S_excess"], color="crimson", ls="--", label="TRACE shared tracts"); a.set_xlabel("quintile of region property (control pool)"); a.set_ylabel("YRI high-frequency excess"); a.legend(fontsize=7); a.set_title("Region properties do move the excess")
fig.suptitle("Stage B - UNTESTED HYPOTHESIS: does the low ghost-like excess in TRACE all-human tracts survive matching? (1000G phase 3 YRI, Vindija33.19; TRACE, Zhang et al. 2026)", fontsize=10)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageB_shared_tract_audit.png", dpi=125); print("ok")
