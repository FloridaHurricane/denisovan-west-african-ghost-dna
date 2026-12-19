import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
V = "/workspace/ghost-dna/followup/stageV/"; J = json.load(open(V + "results/stageV_chr10_sv.json")); S = J["svs"]
fig, ax = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw=dict(width_ratios=[1.35, 1])); plt.subplots_adjust(wspace=0.28)
a = ax[0]; a.axvspan(66.424408, 66.458668, color="#c0392b", alpha=0.15, label="haplotype D tract (Stage T)")
col = {"DEL": "#2471a3", "DUP": "#d35400", "CNV": "#8e44ad", "ALU": "#27ae60"}
items = sorted(S.values(), key=lambda r: r["pos"])
for i, r in enumerate(items):
    e = max(r["end"], r["pos"] + 300); a.plot([r["pos"] / 1e6, e / 1e6], [i, i], lw=6, c=col.get(r["svtype"], "k"), solid_capstyle="butt")
    a.text(e / 1e6 + 0.002, i, "%s %s  carriers %d hap  r2(AFR)=%.3f" % (r["svtype"], r["id"][:22], r["n_carrier_haps"], r["AFR"]["hap_r2"]), va="center", fontsize=7)
a.set_xlim(66.35, 66.75); a.set_yticks([]); a.set_xlabel("chr10 position (Mb, hg19)"); a.invert_yaxis()
for k, c in col.items(): a.plot([], [], lw=6, c=c, label=k)
a.legend(fontsize=8, loc="upper left", bbox_to_anchor=(0, -0.13), ncol=5); a.set_title("A. 1000 Genomes phase 3 SVs in chr10:66.35-66.65 Mb", loc="left", fontweight="bold")
b = ax[1]; ks = [k for k, r in S.items() if r["overlaps_D_tract"] or r["n_carrier_haps"] >= 50]; ks.sort(key=lambda k: S[k]["pos"])
x = np.arange(len(ks)); w = 0.2
for j, (g, c) in enumerate((("YRI", "#c0392b"), ("LWK", "#e67e22"), ("AFR", "#7d3c98"), ("nonAFR", "#7f8c8d"))):
    b.bar(x + (j - 1.5) * w, [S[k][g]["hap_r2"] for k in ks], w, color=c, label=g)
for i, k in enumerate(ks):
    cc = S[k].get("carrier_hap_clusters", {}); b.text(i, 0.95, "on D: %d/%d" % (cc.get("D", 0), S[k]["n_carrier_haps"]), ha="center", fontsize=7.5, rotation=90, va="top")
b.set_xticks(x); b.set_xticklabels(["%s\n%.3f-%.3f" % (S[k]["svtype"], S[k]["pos"] / 1e6, S[k]["end"] / 1e6) for k in ks], fontsize=7.5, rotation=30, ha="right")
b.set_ylim(0, 1); b.axhline(0.8, ls=":", c="k", lw=0.8); b.text(len(ks) - 0.5, 0.81, "r2 0.8 = 'tags'", ha="right", fontsize=7.5)
b.set_ylabel("haplotype r2 with D"); b.legend(fontsize=8, loc="center right"); b.set_title("B. LD between haplotype D and each SV", loc="left", fontweight="bold")
fig.suptitle("Stage V: Denisova-like haplotype D (183 of 5,008 1000G haplotypes) does not tag any 1000 Genomes structural variant (untested hypothesis work)", fontsize=11)
fig.savefig("/workspace/ghost-dna/followup/plots/stageV_chr10_sv.png", dpi=110, bbox_inches="tight"); print("saved")
