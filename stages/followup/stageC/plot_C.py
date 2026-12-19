import json, numpy as np, glob, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import hypergeom
C = "/workspace/ghost-dna/followup/stageC/"
J = json.loads(open(C + "results/stageC_results.json").read().replace("NaN", "null"))
models = ["N_base", "S_struct_T300_m1e-4", "Y_T625_f0.0025", "Y_T625_f0.005", "Y_T625_f0.01", "A_T830_f0.005", "A_T830_f0.01", "B_Y0.0025_A0.005"]
short = ["no ghost", "deep structure", "WA-only 0.25%", "WA-only 0.5%", "WA-only 1%", "all-human 0.5%", "all-human 1%", "both 0.25%+0.5%"]
fig, ax = plt.subplots(1, 3, figsize=(20, 5.5))
a = ax[0]; combos = ["R|GBR_masked|E0", "R|GBR_masked|LIT", "R|CHB_masked|E0", "R|CHB_masked|LIT"]
for i, k in enumerate(combos):
    v = [J["fits"][k]["models"][m]["dLL"] for m in models]; ci = [J["fits"][k]["models"][m]["dLL_ci"] for m in models]
    a.errorbar(np.arange(len(models)) + 0.18 * i - 0.27, v, yerr=[[x - c[0] for x, c in zip(v, ci)], [c[1] - x for x, c in zip(v, ci)]], fmt="o", capsize=2,
               label=k.replace("R|", "").replace("_masked", " (Neanderthal-masked)").replace("|E0", ", no error").replace("|LIT", ", 1%/0.6% error"))
a.axhline(0, color="gray", ls=":"); a.set_xticks(range(len(models))); a.set_xticklabels(short, rotation=35, fontsize=8); a.set_ylabel("log-likelihood vs best model (95% CI)"); a.legend(fontsize=7); a.set_title("2D CSFS model fit (YRI x GBR / CHB)")
a = ax[1]; k = "R|GBR_masked|LIT"; f = J["fits"][k]
a.scatter([f["models"][m]["YRI_excess"] for m in models], [f["models"][m]["nonAfr_excess"] for m in models], c=range(len(models)), cmap="tab10", s=50)
for m, s in zip(models, short): a.annotate(s, (f["models"][m]["YRI_excess"], f["models"][m]["nonAfr_excess"]), fontsize=7)
for pop, mk in (("GBR", "*"), ("CHB", "P")):
    for msk, col in (("masked", "crimson"), ("raw", "salmon")):
        o = J["real"]["R_%s_%s" % (pop, msk)]; a.scatter([o["YRI_excess"]], [o["nonAfr_excess"]], marker=mk, s=160, color=col, label="observed %s %s" % (pop, msk))
a.set_xlabel("YRI high-frequency excess (projected to 20)"); a.set_ylabel("non-African high-frequency excess"); a.legend(fontsize=7); a.set_title("Every model misses the non-African excess (1% / 0.6% error shown)")
# residuals of best model, GBR masked, LIT
R = np.load(C + "results/real_2d.npz")["R_GBR_masked"]
def amat(d):
    q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
P40 = np.array([hypergeom(40, kk, 20).pmf(np.arange(21)) for kk in range(41)])
best = f["best"]; T = sum(np.load(x)["CEU_masked"] for x in glob.glob(C + "simreps/%s/rep*.npz" % best) if "tmp" not in x)
T = T @ amat(0.006); T = 0.99 * T + 0.01 * T[::-1, ::-1, ::-1]; M = P40.T @ (0.5 * T[:, :, 1] + T[:, :, 2])
msk = np.ones_like(M, bool); msk[0, 0] = msk[20, 20] = False
E = M / M[msk].sum() * R[msk].sum(); Z = np.where(msk, (R - E) / np.sqrt(E + 1e-9), np.nan)
im = ax[2].imshow(Z.T, origin="lower", cmap="RdBu_r", vmin=-6, vmax=6); plt.colorbar(im, ax=ax[2], label="(observed - expected) / sqrt(expected)")
ax[2].set_xlabel("derived count in YRI (of 20)"); ax[2].set_ylabel("derived count in GBR (of 20), Neanderthal-masked"); ax[2].set_title("Residuals of best model (%s, with error)" % best)
fig.suptitle("Stage C - UNTESTED HYPOTHESIS: joint YRI x non-African spectrum at Vindija-derived sites (1000G phase 3, Vindija33.19; Neanderthal masking from TRACE, Zhang et al. 2026)", fontsize=10)
fig.tight_layout(); fig.savefig("/workspace/ghost-dna/followup/plots/stageC_2d_csfs.png", dpi=125); print("ok", best)
