import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = "/workspace/ghost-dna/followup/"; R = json.load(open(F + "stageO/results/stageO_denisova_sim.json"))
grp = lambda o: {"none": "baseline", "g2d": "ghost-group input to Denisovan", "dem": "Denisovan demography only", "sup": "separate deep ghost group (sister of stem2)", "supout": "deep outgroup input"}[o["kind"]]
colr = {"baseline": "#7f7f7f", "ghost-group input to Denisovan": "#d62728", "Denisovan demography only": "#2ca02c", "separate deep ghost group (sister of stem2)": "#1f77b4", "deep outgroup input": "#9467bd"}
fig, ax = plt.subplots(1, 2, figsize=(15, 9), gridspec_kw=dict(width_ratios=[1.35, 1]))
keys = list(R.keys()); keys.sort(key=lambda k: (R[k]["model"] != "A1_Ragsdale2023_merger", list(colr).index(grp(R[k])), R[k]["name"])); y = np.arange(len(keys))[::-1]
a = ax[0]; a.axvspan(0.05, 0.44, color="#ffdd99", alpha=.5, label="real private Vin-Den (San+Mbuti) 95% CI"); a.axvline(0.25, color="orange", lw=1)
a.axvspan(-0.17, 0.11, color="#cce5ff", alpha=.5, label="real TRACE-shared Vin-Den (San+Mbuti) 95% CI"); 
for yy, k in zip(y, keys):
    o = R[k]; c = colr[grp(o)]
    a.errorbar(o["priv_dA"]["v"], yy + .12, xerr=1.96 * o["priv_dA"]["se"], fmt="o", color=c, capsize=2, ms=6)
    a.errorbar(o["sh_dA"]["v"], yy - .12, xerr=1.96 * o["sh_dA"]["se"], fmt="o", mfc="white", color=c, capsize=2, ms=5)
a.set_yticks(y); a.set_yticklabels([("Ragsdale " if R[k]["model"].startswith("A1") else "Cousins-like ") + R[k]["name"] for k in keys], fontsize=7); a.axvline(0, color="k", lw=.6)
a.set_xlabel("Vindija - Denisova paired difference in A (filled: Africa-private; open: shared; 95% CI)"); a.legend(fontsize=7, loc="lower right"); a.set_title("(a) Which Denisovan-only effects give private +0.25 with shared ~0?", fontsize=10)
a = ax[1]
for yy, k in zip(y, keys):
    o = R[k]; c = colr[grp(o)]; d = o["priv_A_den"]["v"] - o["sh_A_den"]["v"]; se = np.hypot(o["priv_A_den"]["se"], o["sh_A_den"]["se"]); a.errorbar(d, yy, xerr=1.96 * se, fmt="s", color=c, capsize=2, ms=5)
a.axvspan(-0.1, 0.1, color="#cce5ff", alpha=.5, label="real Denisova-referenced private - shared (San+Mbuti: +0.30 vs +0.26..+0.33)"); a.axvline(0, color="k", lw=.6); a.set_yticks(y); a.set_yticklabels([])
a.set_xlabel("A(Denisova): private minus shared windows (approx. CI)"); a.legend(fontsize=7, loc="lower right"); a.set_title("(b) Denisova-referenced private vs shared A (real: alike)", fontsize=10)
for l, c in colr.items(): ax[0].plot([], [], "o", color=c, label=l)
ax[0].legend(fontsize=6.5, loc="lower right", ncol=1)
fig.suptitle("Stage O - Denisovan-only effects in msprime (UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, .97]); fig.savefig(F + "plots/stageO_denisova_sim.png", dpi=105)
