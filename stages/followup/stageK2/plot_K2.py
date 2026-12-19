import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F = "/workspace/ghost-dna/followup/"; K = json.load(open(F + "stageK/results/stageK_gap_hmmix_denisova.json")); A = json.load(open(F + "stageK2/results/stageK2_gap_full_K79.json")); Z = json.load(open(F + "stageK2/results/stageK2_gap_full.json"))
flt = [("unfiltered_all_derived", "unfiltered\n(all derived)"), ("denisova_filtered", "Denisova-\nderived"), ("vindija_filtered_AFR", "Vindija-\nderived"), ("denisova_and_vindija", "both archaics\nderived"), ("denisova_only_not_vindija", "Denisova-only\n(not Vindija)"), ("vindija_only_not_denisova", "Vindija-only\n(not Denisova)")]
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5), gridspec_kw=dict(width_ratios=[1.5, 1]))
for c, (cv, ttl) in enumerate((("denisova_cov", "controls matched on Denisova covariates"), ("vindija_cov", "controls matched on Vindija covariates"))):
    if c == 1: break
    a = ax[0]
    for j, (D, lab, colr) in enumerate(((K, "stage K (79 control pieces)", "#7f7f7f"), (A, "stage K2, same 79 pieces (re-fetched)", "#1f77b4"), (Z, "stage K2, %d of %d control pieces" % (Z["control_pieces_streamed"], Z["control_pieces_total"]), "#d62728"))):
        for i, (k, nmx) in enumerate(flt):
            key = "%s|%s" % (k, cv)
            if key not in D["gaps"]: continue
            v = D["gaps"][key]; a.errorbar(i + (j - 1) * 0.24, v["gap"], yerr=[[v["gap"] - v["ci"][0]], [v["ci"][1] - v["gap"]]], fmt="o", color=colr, capsize=3, label=lab if i == 0 else None)
    a.set_xticks(range(len(flt))); a.set_xticklabels([f[1] for f in flt], fontsize=8); a.axhline(0, color="k", lw=.7); a.set_ylabel("high-frequency excess gap (TRACE shared - matched controls)"); a.set_title("(a) D&S-style gap, " + ttl + "; 95% bootstrap CI over units", fontsize=9); a.legend(fontsize=8)
a = ax[1]; w = [(k, v) for k, v in Z["gaps"].items() if k.endswith("denisova_cov")]; 
widths = [(v["ci"][1] - v["ci"][0]) for k, v in Z["gaps"].items() if k.endswith("|denisova_cov") and k.split("|")[0] in dict(flt)]; widthsA = [(v["ci"][1] - v["ci"][0]) for k, v in K["gaps"].items() if k.endswith("|denisova_cov") and k.split("|")[0] in dict(flt)]
names = [k.split("|")[0] for k in Z["gaps"] if k.endswith("|denisova_cov") and k.split("|")[0] in dict(flt)]; nK = [k.split("|")[0] for k in K["gaps"] if k.endswith("|denisova_cov") and k.split("|")[0] in dict(flt)]
kd = dict(zip(nK, widthsA)); x = np.arange(len(names)); a.bar(x - .2, [kd.get(n, np.nan) for n in names], .4, color="#7f7f7f", label="stage K"); a.bar(x + .2, widths, .4, color="#d62728", label="stage K2"); a.set_xticks(x); a.set_xticklabels([dict(flt)[n] for n in names], fontsize=7); a.set_ylabel("95% CI width"); a.set_title("(b) CI width, Denisova-matched", fontsize=9); a.legend(fontsize=8)
fig.suptitle("Stage K2 - D&S-style gap with more control pieces (UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, .95]); fig.savefig(F + "plots/stageK2_fullgap.png", dpi=110)
