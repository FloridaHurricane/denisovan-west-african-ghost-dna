import json, sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
I = "/workspace/ghost-dna/followup/stageI/"; P = json.load(open(I + "results/stageI_polarity.json")); M = json.load(open(I + "results/stageI_mandenka_samplesize.json")); Q = sys.argv[1] if len(sys.argv) > 1 else "q90"
items = [("REAL TRACE shared_all6", P["real"][Q]["TRACE_shared_all6"], "k"), ("REAL scan shared", P["real"][Q]["scan_shared"], "k"), ("REAL scan Africa-private", P["real"][Q]["scan_private"], "k")]
nm = {"N_base": "no ghost", "A1_Ragsdale2023_merger": "Ragsdale stem", "COUS": "1.5 Ma ghost (Cousins-like)", "G450": "450 ka ghost (YRI)"}; col = {"N_base": "#888888", "A1_Ragsdale2023_merger": "#1b9e77", "COUS": "#d95f02", "G450": "#7570b3"}
for m, v in P["sims"].items():
    items += [("SIM %s: shared" % nm[m], v[Q]["scan_shared"], col[m]), ("SIM %s: private" % nm[m], v[Q]["scan_private"], col[m])]
fig, ax = plt.subplots(1, 4, figsize=(22, 6.5)); y = np.arange(len(items))[::-1]
for j, (key, ci, title) in enumerate((("A", "A_ci", "Asymmetry A = (N_out - N_in)/(N_out + N_in)\n>0: minor clade outside (major human + Neanderthal)"), ("Nout_over_NH", "Nout_over_NH_ci", "N_out / N_H\n(shared human+Neanderthal branch vs major-clade branch)"), ("pimin_over_dxy_median", "pimin_over_dxy_iqr", "pi_min / d_XY (median, IQR)\nlow = young/pulse-like minor clade"))):
    a = ax[j]
    for yy, (lab, s, c) in zip(y, items):
        if not s.get("n"): continue
        v = s[key]; lo, hi = s[ci]; a.errorbar(v, yy, xerr=[[v - lo], [hi - v]], fmt="s" if lab.startswith("REAL") else "o", color=c, capsize=3, ms=8 if lab.startswith("REAL") else 6)
    a.set_yticks(y); a.set_yticklabels(["%s (n=%d)" % (l, s.get("n", 0)) for l, s, c in items] if j == 0 else []); a.set_title(title, fontsize=10)
    if key == "A": a.axvline(0, color="k", lw=.6)
a = ax[3]; m24 = M["pseudoYRI42_m24"]; m12 = M["pseudoYRI42_m12"]
for k, (mm, lab) in enumerate(((m12, "m=12"), (m24, "m=24"))):
    a.errorbar(mm["mean"], k, xerr=[[mm["mean"] - mm["q025"]], [mm["q975"] - mm["mean"]]], fmt="o", color="#2c7bb6", capsize=4, label="YRI resampled to 42 haplotypes (95% range)" if k == 0 else None)
    a.plot(M["Mandenka_" + lab.replace("=", "")], k, "D", color="#c0392b", ms=9, label="Mandenka observed" if k == 0 else None)
a.axvline(0, color="k", lw=.6); a.set_yticks([0, 1]); a.set_yticklabels(["projection m=12", "projection m=24"]); a.set_ylim(-1, 2); a.legend(fontsize=8); a.set_xlabel("stage G gap")
a.set_title("Is Mandenka ~0 sample-size noise?\n(pseudo-samples of 42 YRI haplotypes, 200 draws)", fontsize=10)
fig.suptitle("Stage I (UNTESTED HYPOTHESIS): branch polarity vs Neanderthal (Vindija) in deep 2-clade windows, real vs msprime calibration (%s depth threshold)" % Q, fontsize=12)
plt.tight_layout(); plt.savefig("/workspace/ghost-dna/followup/plots/stageI_polarity.png", dpi=115); print("saved")
