# Stage M plot (UNTESTED-HYPOTHESIS WORK)
import json, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, numpy as np
d = json.load(open("/workspace/ghost-dna/followup/stageM/results/stageM_geneflow.json"))
MS = [("N_base", "no ghost group"), ("A1_Ragsdale2023_merger", "Ragsdale 2023 stem"), ("COUS", "Cousins-like ghost")]; col = ["grey", "C2", "C3"]
fig, ax = plt.subplots(2, 2, figsize=(13, 9))
for pi_, (key, ttl, ref) in enumerate((("dA_vin_minus_den", "(a) Africa-private: A(Vindija) - A(Denisova)", (0.26, 0.02, 0.50)), ("dR_vin_minus_den", "(b) Africa-private: N_out/N_H (Vindija) - (Denisova)", (1.60, -0.22, 3.42)))):
    a = ax[0, pi_]
    for j, ((m, lb), c) in enumerate(zip(MS, col)):
        xs = []; ys = []; es = []
        for f in (0, 1, 3, 10, 30):
            ks = [k for k, o in d.items() if o["model"] == m and ((f == 0 and o["name"] == "none") or (f == 30 and o["name"] == "t250_f30") or (f in (1, 3, 10) and o["name"].endswith("_f%d" % f)))]
            if not ks: continue
            v = [d[k]["private"][key]["v"] for k in ks]; se = [d[k]["private"][key]["se"] for k in ks]
            xs.append(f if f < 30 else 22); ys.append(np.mean(v)); es.append(1.96 * np.sqrt(sum(s * s for s in se)) / len(ks))
        a.errorbar(np.array(xs) + (j - 1) * 0.3, ys, yerr=es, fmt="o-", color=c, capsize=3, label=lb)
    a.axhspan(ref[1], ref[2], color="k", alpha=.12); a.axhline(ref[0], color="k", lw=1.2, label="real (stage K): %+.2f [%+.2f, %+.2f]" % ref)
    a.set_xticks([0, 1, 3, 10, 22]); a.set_xticklabels(["0", "1%", "3%", "10%", "30%*"]); a.set_xlabel("gene flow into Neanderthals (mean of 200/250/290 ka; *30%: 250 ka only)", fontsize=8); a.legend(fontsize=7); a.set_title(ttl, fontsize=10)
a = ax[1, 0]
for (m, lb), c in zip(MS, col):
    for k, o in d.items():
        if o["model"] != m: continue
        a.plot(o["private"]["A_den"]["v"], o["private"]["A_vin"]["v"], "o", color=c, ms=4, alpha=.7)
    a.plot([], [], "o", color=c, label=lb)
a.plot([0.34], [0.60], "k*", ms=14, label="real (Den +0.34, Vin +0.60)"); lim = [-0.3, 0.75]; a.plot(lim, lim, "k:", lw=.8); a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel("A with Denisova reference"); a.set_ylabel("A with Vindija reference"); a.legend(fontsize=7); a.set_title("(c) Africa-private A, every configuration (30 x 5 Mb each)", fontsize=10)
a = ax[1, 1]; x = np.arange(3); w = 0.25
for j, (nm, lb) in enumerate((("unfiltered", "unfiltered"), ("vindija", "Vindija-derived"), ("denisova", "Denisova-derived"))):
    v = [np.mean([o["gap"][nm]["v"] for o in d.values() if o["model"] == m and o["name"] != "t250_f30"]) for m, _ in MS]
    a.bar(x + (j - 1) * w, v, w, label=lb)
a.axhline(0, color="k", lw=.8); a.set_xticks(x); a.set_xticklabels([lb for _, lb in MS], fontsize=8); a.set_ylabel("proxy gap (shared deep windows - other windows)"); a.legend(fontsize=7)
a.set_title("(d) D&S-style gap PROXY by archaic filter (mean over gene-flow configs)", fontsize=10)
fig.suptitle("Stage M - human-to-Neanderthal gene flow simulations. UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage", fontsize=10); fig.tight_layout()
fig.savefig("/workspace/ghost-dna/followup/plots/stageM_geneflow.png", dpi=110); print("ok")
