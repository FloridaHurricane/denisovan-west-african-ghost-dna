# Stage L plot (UNTESTED-HYPOTHESIS WORK)
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
d = json.load(open("/workspace/ghost-dna/followup/stageL/results/stageL_san_mbuti.json"))
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
a = ax[0, 0]; ks = ["TRACE_shared_all6", "scan_shared", "scan_private", "deepest_tertile_all", "shallowest_tertile_all"]; lb = ["TRACE\nshared_all6", "scan\nshared", "scan\nAfrica-private", "deepest\nthird", "shallowest\nthird"]
v = [d["L1"][k] for k in ks]; r = [x["ratio_SanMbuti_over_YRI"] for x in v]
a.errorbar(range(len(ks)), r, yerr=[[x - y["ratio_ci95"][0] for x, y in zip(r, v)], [y["ratio_ci95"][1] - x for x, y in zip(r, v)]], fmt="o", capsize=3, color="k", label="real (YRI-defined deep windows)")
for m, c in zip(d["L2_sims"], ("grey", "C2", "C3", "C4")):
    s = d["L2_sims"][m]; a.hlines(s["L1_YRI_deep_private"]["target_minor_mean"] / s["L1_YRI_deep_private"]["yri_minor_mean"], 1.6, 2.4, colors=c, lw=2, label="sim %s (private)" % m.split("_")[0])
    a.hlines(s["L1_YRI_deep_shared"]["target_minor_mean"] / s["L1_YRI_deep_shared"]["yri_minor_mean"], 0.6, 1.4, colors=c, lw=1, linestyles="--")
a.axhline(1, color="k", lw=.6); a.set_xticks(range(len(ks))); a.set_xticklabels(lb, fontsize=8); a.set_ylabel("minor-clade freq: San+Mbuti / YRI"); a.legend(fontsize=7)
a.set_title("L1: do YRI's deep minor clades sit more in San/Mbuti?")
a = ax[0, 1]; pops = ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "YRI", "nonAfr"]; w = 0.27
for j, k in enumerate(["TRACE_shared_all6", "scan_shared", "scan_private"]):
    a.bar(np.arange(len(pops)) + (j - 1) * w, [d["L1"][k][p + "_mean"] for p in pops], w, label=k)
a.set_xticks(range(len(pops))); a.set_xticklabels(pops, fontsize=8); a.set_ylabel("mean minor-clade frequency"); a.legend(fontsize=7); a.set_title("L1: minor-clade frequency by population (HGDP/1KG)")
for col, (st, ci, yl) in enumerate((("A", "A_ci95", "A"), ("Nout_NH", "NoutNH_ci95", "N_out / N_H"))):
    a = ax[1, col]; cl = ["scan_shared", "scan_private"]; x = np.arange(2)
    rv = [d["L2_real"][c] for c in cl]; a.errorbar(x - 0.15, [t[st] for t in rv], yerr=[[t[st] - t[ci][0] for t in rv], [t[ci][1] - t[st] for t in rv]], fmt="o", color="k", capsize=3, label="real San+Mbuti target (Vindija)")
    for j, (m, c) in enumerate(zip(d["L2_sims"], ("grey", "C2", "C3", "C4"))):
        a.plot(x + 0.05 + 0.05 * j, [d["L2_sims"][m][cc][st] for cc in cl], "s", color=c, label="sim " + m.split("_")[0])
    a.set_xticks(x); a.set_xticklabels(["scan shared (n=%d)" % rv[0]["n"], "scan Africa-private (n=%d)" % rv[1]["n"]]); a.set_ylabel(yl); a.legend(fontsize=7)
    a.set_title("L2: stage I branch test with San+Mbuti as target (14 Mb scan)")
fig.suptitle("Stage L - San/Mbuti polarity. UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage", fontsize=10)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageL_polarity.png", dpi=110); print("ok")
