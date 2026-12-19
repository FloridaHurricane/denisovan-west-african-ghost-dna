import sys, glob, json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); from summ_U import *
J = json.load(open(U + "results/stageU_tract_shape.json")); z = np.load(U + "results/real_records.npz"); R = z["R"]
def simrecs(m): return np.vstack([np.load(f)["recs"] for f in sorted(glob.glob(SC + "sim/%s/rep*.npz" % m))])
col = {"S": "#c0392b", "P": "#2471a3", "O": "#7f8c8d", "N": "#000000"}
fig, ax = plt.subplots(2, 3, figsize=(18, 10.5)); plt.subplots_adjust(hspace=0.33, wspace=0.27)
# A: length excess survival
a = ax[0, 0]
def surv(L, c, ls, lab):
    x = np.sort(L / 1e3 - 50); a.plot(x, 1 - np.arange(len(x)) / len(x), c=c, ls=ls, lw=2 if ls == "-" else 1.5, label=lab)
for c in range(3): surv(R[R[:, 0] == c][:, 1], col[CLS[c]], "-", "real %s (n=%d)" % (CLS[c], (R[:, 0] == c).sum()))
A = simrecs("A_T830_f0.01"); surv(A[A[:, 0] == 0][:, 1], "#e67e22", "--", "sim all-human ghost (S)")
Y = simrecs("Y_T625_f0.01"); surv(Y[Y[:, 0] == 1][:, 1], "#27ae60", "--", "sim West-Africa-only ghost (P)")
Nb = simrecs("N_base"); Nb = Nb[Nb[:, 0] < 3]; surv(Nb[:, 1], "#8e44ad", "--", "sim no ghost, false calls (all)")
a.set_yscale("log"); a.set_xlim(0, 200); a.set_ylim(1e-3, 1); a.set_xlabel("tract length minus 50 kb (kb)"); a.set_ylabel("fraction of tracts longer"); a.legend(fontsize=7.5); a.set_title("A. Tract lengths (TRACE minimum is 50 kb)", loc="left", fontweight="bold", fontsize=11)
# B: profiles
a = ax[0, 1]; x = np.r_[np.linspace(-1, 0, 10, endpoint=False) + 0.05, np.linspace(0, 1, 8, endpoint=False) + 1 / 16, np.linspace(1, 2, 10, endpoint=False) + 0.05]
for c in (0, 1, 2, 3): a.plot(x, J["real"][CLS[c]]["profile"], c=col[CLS[c]], lw=2.2, label="real " + CLS[c] + (" (random control segments)" if c == 3 else ""))
a.plot(x, J["sim"]["A_T830_f0.01"]["classes"]["S"]["profile"], c="#e67e22", ls="--", lw=1.8, label="sim all-human ghost, S")
a.plot(x, J["sim"]["Y_T625_f0.01"]["classes"]["P"]["profile"], c="#27ae60", ls="--", lw=1.8, label="sim WA-only ghost, P")
a.plot(x, J["sim"]["A_T830_f0.01"]["classes"]["N"]["profile"], c="#bdc3c7", ls=":", lw=1.8, label="sim controls")
a.axvline(0, c="k", lw=0.6); a.axvline(1, c="k", lw=0.6); a.set_xlabel("position (flank 100 kb | tract scaled to 1 | flank 100 kb)"); a.set_ylabel("divergence of carrier haplotype / far-flank baseline"); a.legend(fontsize=7.5); a.set_title("B. Edge profile of the carrier haplotype", loc="left", fontweight="bold", fontsize=11)
# C: R by class
a = ax[0, 2]; labs = []; k = 0
def bar(lbl, v, ci, c, hatch=None):
    global k; a.bar(k, v, color=c, hatch=hatch, alpha=0.9); a.errorbar(k, v, yerr=[[v - ci[0]], [ci[1] - v]], c="k", capsize=3); labs.append(lbl); k += 1
for c in range(4): s = J["real"][CLS[c]]; bar("real " + CLS[c], s["R_means"], s["R_means_ci"], col[CLS[c]])
k += 1; labs.append("")
for m, cl, nm in (("A_T830_f0.01", "S", "all-human S"), ("D2_A830f0.01_Y625f0.11", "S", "two-source D2 S"), ("D3_A830f0.005_Y625f0.2", "S", "two-source D3 S"), ("B_Y625f0.005_A830f0.005", "S", "both B S"), ("Y_T625_f0.01", "P", "WA-only P"), ("B2_DS2020_f0.11", "P", "WA-only 11% P"), ("A2_Ragsdale2023_contmig", "P", "Ragsdale A2 P"), ("N_base", "S", "no ghost S")):
    s = J["sim"][m]["classes"][cl]
    if "R_means_ci" in s: bar(nm, s["R_means"], s["R_means_ci"], "#f5cba7", "//")
    else: a.bar(k, s["R_means"], color="#f5cba7", hatch="//"); labs.append(nm + " (n=%d)" % s["n"]); k += 1
a.axhline(J["real"]["N"]["R_means"], c="k", ls=":", lw=1); a.set_xticks(range(len(labs))); a.set_xticklabels(labs, rotation=60, ha="right", fontsize=8); a.set_ylim(0.8, 2.4); a.set_ylabel("R = divergence inside tract / flanks")
a.set_title("C. Depth of called tracts: real vs simulated callers", loc="left", fontweight="bold", fontsize=11)
# D: posterior gradient
a = ax[1, 0]; xs = [0, 1, 2]
for nm, c in (("S", "#c0392b"), ("P+O", "#7f8c8d")):
    d = J["real_post"][nm]; ks = [k_ for k_ in ("<=0.97", "0.98", ">=0.99") if k_ in d]; v = [d[k_]["R_means"] for k_ in ks]; lo = [d[k_]["R_ci"][0] for k_ in ks]; hi = [d[k_]["R_ci"][1] for k_ in ks]
    a.errorbar(xs[:len(ks)], v, yerr=[np.array(v) - lo, np.array(hi) - v], c=c, marker="o", lw=2, capsize=3, label="real %s by TRACE posterior (n=%s)" % (nm, "/".join(str(d[k_]["n"]) for k_ in ks)))
for m, cl, c, nm in (("A_T830_f0.01", "S", "#e67e22", "sim all-human ghost S"), ("D2_A830f0.01_Y625f0.11", "S", "#d4ac0d", "sim two-source D2 S"), ("Y_T625_f0.01", "P", "#27ae60", "sim WA-only P")):
    a.plot(xs, J["sim"][m]["classes"][cl]["span_tertiles_R"], c=c, ls="--", marker="s", label=nm + " by branch-length tertile")
a.axhline(J["real"]["N"]["R_means"], c="k", ls=":"); a.set_xticks(xs); a.set_xticklabels(["low", "middle", "high"]); a.set_xlabel("TRACE confidence (real posterior bins <=0.97 / 0.98 / >=0.99; sim span tertiles)"); a.set_ylabel("R"); a.legend(fontsize=7.2); a.set_title("D. Does depth rise with confidence?", loc="left", fontweight="bold", fontsize=11)
# E: mixture pi
a = ax[1, 1]; M = J["mixture"]; Gs = [v["R"] for v in M["G_components"].values()]; RF = M["F_R_Nbase_calls"]; RGm = np.median(Gs)
items = []
for nm, key in (("S all", ("real", "S")), ("P all", ("real", "P")), ("O all", ("real", "O"))): items.append((nm, J["real"][key[1]]["R_means"], J["real"][key[1]]["R_means_ci"]))
for nm, key in (("S low", ("S", "<=0.97")), ("S mid", ("S", "0.98")), ("S high", ("S", ">=0.99")), ("P+O low", ("P+O", "<=0.97")), ("P+O mid", ("P+O", "0.98")), ("P+O high", ("P+O", ">=0.99"))):
    d = J["real_post"][key[0]][key[1]]; items.append((nm, d["R_means"], d["R_ci"]))
for i, (nm, r, ci) in enumerate(items):
    p = [(v - RF) / (RGm - RF) for v in (r, ci[0], ci[1])]; a.barh(i, p[0], color="#c0392b" if nm.startswith("S") else ("#2471a3" if nm.startswith("P ") else "#7f8c8d")); a.errorbar(p[0], i, xerr=[[p[0] - p[1]], [p[2] - p[0]]], c="k", capsize=3)
a.set_yticks(range(len(items))); a.set_yticklabels([x[0] for x in items]); a.invert_yaxis(); a.axvline(1, c="k", ls=":"); a.axvline(0, c="k", lw=0.6); a.set_xlabel("share of calls that look like deep ghost carriers\n(0 = no-ghost false-call depth %.2f, 1 = ghost-model depth %.2f)" % (RF, RGm)); a.set_title("E. Depth-implied mixture", loc="left", fontweight="bold", fontsize=11)
# F: R vs length excess plane
a = ax[1, 2]
for c in range(3): s = J["real"][CLS[c]]; a.errorbar(s["L_excess50_kb"], s["R_means"], yerr=[[s["R_means"] - s["R_means_ci"][0]], [s["R_means_ci"][1] - s["R_means"]]], xerr=[[s["L_excess50_kb"] - s["L_excess50_kb_ci"][0]], [s["L_excess50_kb_ci"][1] - s["L_excess50_kb"]]], c=col[CLS[c]], marker="o", ms=10, lw=1.5, label="real " + CLS[c])
for m, d in J["sim"].items():
    for cl, s in d["classes"].items():
        if cl == "N" or "R_means" not in s or s["n"] < 100: continue
        a.scatter(s["L_excess50_kb"], s["R_means"], marker={"S": "s", "P": "^", "O": "D"}[cl], c="#f0b27a" if "A830" in m or "A_T" in m else "#82e0aa", edgecolor="k", s=40)
        if cl in ("S",) or m in ("Y_T625_f0.01", "B2_DS2020_f0.11"): a.annotate(m.split("_")[0] + m.split("_")[1][:5] + ":" + cl, (s["L_excess50_kb"], s["R_means"]), fontsize=6.5, xytext=(3, 3), textcoords="offset points")
a.set_xlabel("mean tract length above 50 kb (kb)"); a.set_ylabel("R (depth)"); a.legend(fontsize=8); a.set_title("F. Real classes (circles) vs simulated callers (squares S, triangles P, diamonds O)", loc="left", fontweight="bold", fontsize=9.5)
fig.suptitle("Stage U: tract shape of TRACE Ghost calls in 1000 Genomes YRI, chr18-22 (untested hypothesis; simulated callers = stage D/F TRACE-like proxy)", fontsize=12, y=0.96)
fig.savefig("/workspace/ghost-dna/followup/plots/stageU_tract_shape.png", dpi=105, bbox_inches="tight"); print("saved")
