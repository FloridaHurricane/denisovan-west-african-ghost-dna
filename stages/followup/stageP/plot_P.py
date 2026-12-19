import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
PD = "/workspace/ghost-dna/followup/stageP/"; R = json.load(open(PD + "results/stageP_combined.json")); TC = "trace_strict"
fd = [0, 2, 5, 10]; fh = [0, 1, 3, 5]; models = [("COUS", "Cousins-like (20% ghost-group admixture)"), ("COUS5", "Cousins-like, 5% admixture"), ("A1_Ragsdale2023_merger", "Ragsdale 2023 (merger + stem migration)")]
fig = plt.figure(figsize=(15, 15)); gs = fig.add_gridspec(4, 3, height_ratios=[1, 1, 1, 1.5], hspace=.5, wspace=.3)
for i, (m, title) in enumerate(models):
    for j, (q, lab, cm, vr) in enumerate((("private_dA", "Africa-private dA (target +0.25)", "RdBu_r", (-.4, .4)), (TC + "_dA", "TRACE-like (strict) dA (target -0.03)", "RdBu_r", (-.4, .4)), (None, "joint chi2, 2 dof (target 0; <5.99 = fits both)", "viridis_r", (0, 12)))):
        ax = fig.add_subplot(gs[i, j]); M = np.full((len(fd), len(fh)), np.nan); T = [[""] * len(fh) for _ in fd]
        for a, d in enumerate(fd):
            for b, h in enumerate(fh):
                o = R.get("%s|d%d_h%d" % (m, d, h))
                if not o: continue
                if q: v = o[q]["v"]; M[a, b] = v; T[a][b] = "" if np.isnan(v) else "%+.2f\n(%.2f)" % (v, o[q]["se"])
                else:
                    c = o["fit2_" + TC]["chi2"]; M[a, b] = c; T[a][b] = "" if np.isnan(c) else "%.1f" % c
        im = ax.imshow(M, cmap=cm, vmin=vr[0], vmax=vr[1], aspect="auto"); ax.set_xticks(range(len(fh))); ax.set_xticklabels(["%d%%" % h for h in fh]); ax.set_yticks(range(len(fd))); ax.set_yticklabels(["%d%%" % d for d in fd])
        for a in range(len(fd)):
            for b in range(len(fh)): ax.text(b, a, T[a][b], ha="center", va="center", fontsize=8)
        ax.add_patch(plt.Rectangle((0.5, 0.5), 3, 2, fill=False, ec="k", ls="--", lw=1.5))   # 'realistic' box: ghost-group input to Denisova 2-5%, human->Neanderthal 1-5%
        ax.set_xlabel("human -> Neanderthal flow (250 ka)", fontsize=8); ax.set_ylabel("ghost group -> Denisovan (350 ka)", fontsize=8); ax.set_title(title + "\n" + lab, fontsize=8)
        if np.all(np.isnan(M)): ax.text(1.5, 1.5, "no TRACE-like windows:\nthis baseline makes no\nTRACE-like shared calls", ha="center", va="center", fontsize=9, color="gray")
ax = fig.add_subplot(gs[3, :]); col = {"COUS": "#d62728", "COUS5": "#ff7f0e", "A1_Ragsdale2023_merger": "#1f77b4"}
ax.axvspan(0.05, 0.44, color="#ffdd99", alpha=.5, label="real private dA 95% CI"); ax.axhspan(-0.17, 0.11, color="#cce5ff", alpha=.5, label="real TRACE-shared dA 95% CI"); ax.plot([0.25], [-0.03], "k*", ms=14, label="real point estimates")
for k, o in R.items():
    if np.isnan(o["private_dA"]["v"]) or np.isnan(o[TC + "_dA"]["v"]): continue
    p = o["params"]; real = 0.02 <= p["fd"] <= 0.05 and 0.01 <= p["fh"] <= 0.05
    ax.errorbar(o["private_dA"]["v"], o[TC + "_dA"]["v"], xerr=o["private_dA"]["se"], yerr=o[TC + "_dA"]["se"], fmt="o" if real else "x", color=col[o["model"]], alpha=.85 if real else .35, ms=6, elinewidth=.6)
for m, c in col.items(): ax.plot([], [], "o", color=c, label=m)
ax.plot([], [], "o", color="gray", label="filled: realistic grid (2-5% / 1-5%)"); ax.plot([], [], "x", color="gray", label="x: other (+/-1 SE)")
ax.set_xlabel("simulated private Vindija-Denisova dA"); ax.set_ylabel("simulated TRACE-like (strict) dA"); ax.legend(fontsize=7, ncol=2, loc="lower right"); ax.set_title("Joint view: a model fits both only if it lands in both bands", fontsize=9)
fig.suptitle("Stage P - combined Denisovan ghost-group input + human->Neanderthal flow (UNTESTED HYPOTHESIS; 'ghost group' = unsampled lineage; TRACE-like = proxy)", fontsize=10); fig.savefig("/workspace/ghost-dna/followup/plots/stageP_combined.png", dpi=100, bbox_inches="tight")
