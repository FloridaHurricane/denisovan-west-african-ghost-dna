import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = "/workspace/ghost-dna/followup/"; R = json.load(open(F + "stageN/results/stageN_altai.json")); L2 = json.load(open(F + "stageL2/results/stageL2_san_mbuti_denisova.json"))["real"]
col = {"alt": "#1f77b4", "vin": "#2ca02c", "den": "#d62728"}; nm = {"alt": "Altai Neanderthal", "vin": "Vindija 33.19", "den": "Altai Denisovan"}
fig, ax = plt.subplots(2, 2, figsize=(14, 9.5)); a = ax[0, 0]
sets = [("TRACE_shared_all6", "TRACE\nshared_all6"), ("scan_shared", "scan\nshared"), ("scan_private", "scan\nAfrica-private")]
for i, (k, lab) in enumerate(sets):
    v = R["san"][k]["all"]
    for j, t in enumerate(("alt", "vin", "den")):
        if t in v and isinstance(v.get(t), dict): x, ci = v[t]["A"], v[t]["A_ci"]
        elif k in L2 and t in ("vin", "den") and "den" in L2[k]: x, ci = L2[k][t]["A"], L2[k][t]["A_ci95"]
        else: continue
        a.errorbar(i + (j - 1) * 0.22, x, yerr=[[x - ci[0]], [ci[1] - x]], fmt="o" if t != "alt" else "s", color=col[t], capsize=3, label=nm[t] if i == 0 else None, ms=7, mfc=col[t] if (t in v and isinstance(v.get(t), dict)) else "white")
a.set_xticks(range(3)); a.set_xticklabels([s[1] for s in sets]); a.set_ylabel("A = (N_out - N_in)/(N_out + N_in)"); a.set_title("(a) San+Mbuti target, 1-Mb block jackknife 95% CI\n(open symbols: Vindija/Denisova from stage L2, same windows)", fontsize=10); a.legend(fontsize=8); a.axhline(0, color="gray", lw=.5)
a = ax[0, 1]; ys = [("yoruba_private", "Yoruba target\nAfrica-private\n(all)"), ("yoruba_private_panAfrican", "pan-African\nsubset"), ("yoruba_private_WestAfricaOnly", "West-Africa-only\nsubset")]
for i, (k, lab) in enumerate(ys):
    v = R["yri"][k]["all"]
    if "tags" not in v: continue
    for j, t in enumerate(("alt", "vin", "den")):
        if t in v: x, ci = v[t]["A"], v[t]["A_ci"]; a.errorbar(i + (j - 1) * 0.22, x, yerr=[[x - ci[0]], [ci[1] - x]], fmt="o" if t != "alt" else "s", color=col[t], capsize=3, ms=7, label=nm[t] if i == 0 else None)
a.set_xticks(range(3)); a.set_xticklabels([s[1] for s in ys]); a.set_ylabel("A"); a.set_title("(b) Yoruba target (1000 Genomes), Africa-private windows", fontsize=10); a.axhline(0, color="gray", lw=.5); a.legend(fontsize=8)
a = ax[1, 0]; pairs = [("alt_minus_den", "Altai - Denisova"), ("vin_minus_den", "Vindija - Denisova"), ("alt_minus_vin", "Altai - Vindija")]; cases = [("san", "scan_private", "San+Mbuti private"), ("yri", "yoruba_private", "Yoruba private"), ("san", "private_present_in_YRI", "San private, also in YRI")]
for i, (tg, k, lab) in enumerate(cases):
    v = R[tg][k]["all"]
    for j, (p, pl) in enumerate(pairs):
        if p in v: x = v[p]["dA"]; ci = v[p]["dA_ci"]; a.errorbar(i + (j - 1) * 0.22, x, yerr=[[x - ci[0]], [ci[1] - x]], fmt="D", color=["#1f77b4", "#9467bd", "#7f7f7f"][j], capsize=3, label=pl if i == 0 else None)
a.set_xticks(range(len(cases))); a.set_xticklabels([c[2] for c in cases], fontsize=8); a.axhline(0, color="k", lw=.7); a.set_ylabel("paired difference in A"); a.set_title("(c) Is the excess Neanderthal-wide? (Altai - Vindija near 0, both above Denisova)", fontsize=10); a.legend(fontsize=8)
a = ax[1, 1]; sel = ["all", "gq>=100", "gq>=150", "dp_mid", "hom_only", "strict"]; v0 = R["san"]["scan_private"]
for j, (p, pl) in enumerate(pairs[:2]):
    xs = []; 
    for i, s in enumerate(sel):
        v = v0[s]
        if p in v: x = v[p]["dA"]; ci = v[p]["dA_ci"]; a.errorbar(i + (j - .5) * 0.25, x, yerr=[[x - ci[0]], [ci[1] - x]], fmt="D", color=["#1f77b4", "#9467bd"][j], capsize=3, label=pl if i == 0 else None)
a.set_xticks(range(len(sel))); a.set_xticklabels(sel, fontsize=8, rotation=20); a.axhline(0, color="k", lw=.7); a.set_ylabel("paired difference in A (San+Mbuti private)"); a.set_title("(d) Genotype-quality / depth / het / mask filters on the archaic calls", fontsize=10); a.legend(fontsize=8)
fig.suptitle("Stage N - Altai Neanderthal check of the Vindija-specific excess (UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, .96]); fig.savefig(F + "plots/stageN_altai.png", dpi=110)
