import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
Q = "/workspace/ghost-dna/followup/stageQ/results/"; R = json.load(open(Q + "stageQ2_paired.json")); Q1 = json.load(open(Q + "stageQ_robustness.json"))["yoruba_vindija"]
col = {"yri": "#d62728", "san": "#1f77b4"}; lab = {"yri": "Yoruba (150)", "san": "San+Mbuti (87)"}
fig, ax = plt.subplots(2, 2, figsize=(14, 10)); a = ax[0, 0]
for t in ("yri", "san"):
    o = R[t]; ks = [0] + [int(k) for k in o["drop_top"]]; v = [o["dA"]["v"]] + [d["v"] for d in o["drop_top"].values()]; se = [o["dA"]["se"]] + [d["se"] for d in o["drop_top"].values()]
    a.errorbar(np.array(ks) + (0.3 if t == "san" else 0), v, yerr=1.96 * np.array(se), fmt="o-", color=col[t], capsize=3, label=lab[t] + ": paired Vindija - Denisova, 95% CI")
ks = [0] + [int(k) for k in Q1["drop_top"]]; v = [Q1["implied_excess_vs_den"]["v"]] + [d["excess"] for d in Q1["drop_top"].values()]
a.plot(ks, v, "x--", color="gray", label="stage Q (Vindija side only, Denisova fixed): looked broad")
a.axhline(0, color="k", lw=.8); a.axhspan(0.05, 0.44, color="#ffdd99", alpha=.3, label="original private excess CI (San+Mbuti)"); a.set_xlabel("top-contributing windows dropped"); a.set_ylabel("Vindija - Denisova dA"); a.legend(fontsize=7); a.set_title("(a) Paired: ~10 windows carry the excess", fontsize=10)
a = ax[0, 1]
for t in ("yri", "san"): a.hist(np.array(R[t]["_arrays"]["loo"]), bins=40, alpha=.55, color=col[t], label=lab[t])
a.set_xlabel("leave-one-out influence on dA (+ = window pushes the excess up)"); a.set_ylabel("windows"); a.legend(fontsize=8); a.set_title("(b) Influence distribution: a right tail of strongly discordant windows", fontsize=10)
top = {(x["ch"], x["s0"]) for t in ("yri", "san") for x in R[t]["top10"]}
for j, t in enumerate(("yri", "san")):
    a = ax[1, j]; A = R[t]["_arrays"]; order = sorted(range(len(A["ch"])), key=lambda i: (int(A["ch"][i]), A["s0"][i])); c = np.array(A["contrib"])[order]
    a.bar(range(len(c)), c, color=["#555" if int(A["ch"][i]) % 2 else "#aaa" for i in order], width=1)
    other = {(x["ch"], x["s0"]) for x in R["san" if t == "yri" else "yri"]["top10"]}
    for k, i in enumerate(order):
        key = (A["ch"][i], A["s0"][i])
        if key in {(x["ch"], x["s0"]) for x in R[t]["top10"]}:
            sh = any(key[0] == o[0] and abs(key[1] - o[1]) <= 50000 for o in other)
            a.plot(k, c[k] + .002, "v", color="#d62728" if sh else "#ff7f0e", ms=6); a.text(k, c[k] + .005, "%s:%.2f" % (key[0], key[1] / 1e6), fontsize=6, rotation=90, ha="center")
    a.axhline(0, color="k", lw=.5); a.set_xlabel("windows in genome order; red = top 10 in both panels"); a.set_ylabel("contribution to dA")
    a.set_title("(%s) %s: top 10 hold %d%% of the positive contribution" % ("cd"[j], lab[t], round(100 * R[t]["pos_contrib_share_top"]["10"])), fontsize=10)
fig.suptitle("Stage Q2 - paired per-window robustness of the Vindija-minus-Denisova excess, Africa-private windows (UNTESTED HYPOTHESIS)", fontsize=11); fig.tight_layout(rect=[0, 0, 1, .96]); fig.savefig("/workspace/ghost-dna/followup/plots/stageQ2_paired.png", dpi=100)
