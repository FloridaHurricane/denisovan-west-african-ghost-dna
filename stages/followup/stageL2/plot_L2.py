# Stage L2 plot (UNTESTED-HYPOTHESIS WORK)
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
d = json.load(open("/workspace/ghost-dna/followup/stageL2/results/stageL2_san_mbuti_denisova.json")); k = json.load(open("/workspace/ghost-dna/followup/stageK/results/stageK_polarity_denisova.json"))
kd = json.load(open("/workspace/ghost-dna/followup/stageK/results/stageK_polarity_vin_minus_den.json"))
sets = ["TRACE_shared_all6", "scan_shared", "scan_private"]; lb = ["TRACE\nshared_all6", "scan\nshared", "scan\nAfrica-private"]; mc = dict(zip(d["sims"], ("grey", "C2", "C3", "C4")))
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
for col, (st, ci, yl) in enumerate((("A", "A_ci95", "A"), ("Nout_NH", "NoutNH_ci95", "N_out / N_H"))):
    a = ax[0, col]
    for j, (r, nm, mk) in enumerate((("vin", "Vindija", "o"), ("den", "Denisova", "s"))):
        v = [d["real"][s][r] for s in sets]; x = np.arange(3) + (j - 0.5) * 0.25
        a.errorbar(x, [t[st] for t in v], yerr=[[t[st] - t[ci][0] for t in v], [t[ci][1] - t[st] for t in v]], fmt=mk, capsize=3, label="real San+Mbuti, %s" % nm)
    for m, c in mc.items():
        a.plot([1.35], [d["sims"][m]["shared"]["den"][st]], "x", color=c); a.plot([2.35], [d["sims"][m]["private"]["den"][st]], "x", color=c, label="sim %s (Den)" % m.split("_")[0])
    a.set_xticks(range(3)); a.set_xticklabels(lb, fontsize=8); a.set_ylabel(yl); a.legend(fontsize=6); a.set_title("(%s) San+Mbuti target, 1-Mb block jackknife 95%% CI" % "ab"[col], fontsize=10)
a = ax[1, 0]; x = np.arange(3)
rv = [d["real"][s]["vin_minus_den"] for s in sets]; a.errorbar(x - 0.15, [t["dA"] for t in rv], yerr=[[t["dA"] - t["dA_ci95"][0] for t in rv], [t["dA_ci95"][1] - t["dA"] for t in rv]], fmt="o", capsize=3, label="San+Mbuti target (L2)")
kv = [kd[s] for s in ("TRACE_shared_all6", "scan_shared", "scan_private")]; a.errorbar(x + 0.15, [t["dA_vin_minus_den"] for t in kv], yerr=[[t["dA_vin_minus_den"] - t["dA_ci95"][0] for t in kv], [t["dA_ci95"][1] - t["dA_vin_minus_den"] for t in kv]], fmt="s", capsize=3, label="Yoruba target (stage K)")
a.axhline(0, color="k", lw=.8); a.set_xticks(x); a.set_xticklabels(lb, fontsize=8); a.set_ylabel("A(Vindija) - A(Denisova)"); a.legend(fontsize=7); a.set_title("(c) Is the Vindija-specific excess target-independent?", fontsize=10)
a = ax[1, 1]; kk = [k["real"][s]["den"] for s in sets]; ll = [d["real"][s]["den"] for s in sets]
a.errorbar(x - 0.15, [t["A"] for t in kk], yerr=[[t["A"] - t["A_ci95"][0] for t in kk], [t["A_ci95"][1] - t["A"] for t in kk]], fmt="s", capsize=3, label="Denisova ref, Yoruba target (K)")
a.errorbar(x + 0.15, [t["A"] for t in ll], yerr=[[t["A"] - t["A_ci95"][0] for t in ll], [t["A_ci95"][1] - t["A"] for t in ll]], fmt="o", capsize=3, label="Denisova ref, San+Mbuti target (L2)")
a.set_xticks(x); a.set_xticklabels(lb, fontsize=8); a.set_ylabel("A (Denisova reference)"); a.legend(fontsize=7); a.set_title("(d) Denisova-referenced A: Yoruba vs San+Mbuti target", fontsize=10)
fig.suptitle("Stage L2 - San/Mbuti polarity with Denisova and Vindija. UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage", fontsize=10); fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageL2_polarity.png", dpi=110); print("ok")
