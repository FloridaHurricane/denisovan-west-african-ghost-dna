#!/usr/bin/env python3
"""GD-56 part 6 summary figure. UNTESTED HYPOTHESIS WORK; open 1000G data."""
import json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F5 = "/workspace/ghost-dna/catalog/followup5/results/"
S = json.load(open(F5 + "summary5_final_rescore.json"))["runs"]
DB = json.load(open(F5 + "dbo_distribution_real_vs_sim.json"))
REAL = {"deep": {"den": 34, "nea": 20, "neither": 134, "both": 15}, "ge34.15": {"den": 12, "nea": 4, "neither": 70, "both": 7}, "den_f1015": 8}
REAL["deep_all"] = sum(REAL["deep"].values()); REAL["ge_all"] = sum(REAL["ge34.15"].values())
order = ["pyrho_yri_ragsdale_continuous_migration", "decode2019_ragsdale_continuous_migration",
         "pyrho_yri_ragsdale_merger_with_stem_migration", "decode2019_ragsdale_merger_with_stem_migration",
         "pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20", "decode2019_cousins2025_structured_split1.5Ma_merge290ka_80_20"]
gc = [k for k in S if "_gc_" in k]
keys = order + gc
lab = {"pyrho_yri_ragsdale_continuous_migration": "Ragsdale 2023\ncontinuous\n(pyrho YRI)",
       "decode2019_ragsdale_continuous_migration": "Ragsdale 2023\ncontinuous\n(deCODE 2019)",
       "pyrho_yri_ragsdale_merger_with_stem_migration": "Ragsdale 2023\nmerger\n(pyrho YRI)",
       "decode2019_ragsdale_merger_with_stem_migration": "Ragsdale 2023\nmerger\n(deCODE 2019)",
       "pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20": "Cousins 2025\nstructured\n(pyrho YRI)",
       "decode2019_cousins2025_structured_split1.5Ma_merge290ka_80_20": "Cousins 2025\nstructured\n(deCODE 2019)"}
for k in gc: lab[k] = "Ragsdale 2023 merger\n+ gene conversion\n(pyrho YRI)"
CAT = "masked_archaic_plus_strict|blockrule_sim|catalog_metric"; OLD = "masked_archaic_plus_strict|blockrule_sim|old_sim_metric"
def E(k, v): return S[k][v]["per_genome_2.8Gb_reweighted"]
def SE(k, v): return S[k][v]["per_genome_se"]
names = ["Real\n1000G AFR\n(catalog)"] + [lab[k] for k in keys]
x = np.arange(len(names)); w = 0.27
fig, axes = plt.subplots(1, 3, figsize=(19, 6.6))
# Panel A
ax = axes[0]
da = [REAL["deep_all"]] + [E(k, CAT)["deep_all"] for k in keys]
dd = [REAL["deep"]["den"]] + [E(k, CAT)["deep_den"] for k in keys]
gd = [REAL["ge34.15"]["den"]] + [E(k, CAT)["ge_den"] for k in keys]
se_da = [0] + [SE(k, CAT)["deep_all"] for k in keys]; se_dd = [0] + [SE(k, CAT)["deep_den"] for k in keys]; se_gd = [0] + [SE(k, CAT)["ge_den"] for k in keys]
for off, vals, se, c, l in ((-w, da, se_da, "#4c72b0", "Deep stretches, all types (dbo10 >= 20)"), (0, dd, se_dd, "#dd8452", "Deep, Denisovan-looking"), (w, gd, se_gd, "#55a868", "Denisovan-looking at >= 34.15 (chr10 block D level)")):
    b = ax.bar(x + off, vals, w, yerr=se, color=c, label=l, capsize=2, edgecolor=["k"] + ["none"] * len(keys), linewidth=1.2)
    for xi, v in zip(x + off, vals):
        ax.text(xi, max(v, 0.3) * 1.25, ("%.0f" % v) if v >= 10 else ("%.1f" % v), ha="center", va="bottom", fontsize=7.5, rotation=90)
ax.set_yscale("symlog", linthresh=1); ax.set_ylim(0, 30000)
ax.set_xticks(x); ax.set_xticklabels(names, fontsize=7.5, rotation=18, ha="right")
ax.set_ylabel("Stretches per genome (symlog scale)")
ax.set_title("A. Per-genome counts, fixed catalog metric\n(archaic + strict mask, 5-30% block rule, 600 reps)", fontsize=11)
ax.legend(fontsize=8, loc="upper left"); ax.grid(axis="y", alpha=0.3)
# Panel B
ax = axes[1]
before = [E(k, OLD)["deep_neither"] / E(k, OLD)["deep_both"] for k in keys]
after = [E(k, CAT)["deep_neither"] / E(k, CAT)["deep_both"] for k in keys]
xb = np.arange(len(keys))
ax.bar(xb - 0.2, before, 0.4, color="#c44e52", label="Before fix (old simulation type metric)")
ax.bar(xb + 0.2, after, 0.4, color="#4c72b0", label="After fix (catalog type metric)")
for xi, v in zip(xb - 0.2, before): ax.text(xi, v * 1.08, "%.2f" % v, ha="center", fontsize=7.5)
for xi, v in zip(xb + 0.2, after): ax.text(xi, v * 1.08, "%.2f" % v, ha="center", fontsize=7.5)
rv = REAL["deep"]["neither"] / REAL["deep"]["both"]; rt = 227 / 15
ax.axhline(rv, color="k", ls="--", lw=1.5, label="Real 1000G AFR verified catalog: 134/15 = %.1f" % rv)
ax.axhline(rt, color="gray", ls=":", lw=1.5, label="Real 1000G AFR Tier-1 (pre-verification): 227/15 = %.1f" % rt)
ax.set_yscale("log"); ax.set_ylim(0.005, 60)
ax.set_xticks(xb); ax.set_xticklabels([lab[k] for k in keys], fontsize=7.5, rotation=18, ha="right")
ax.set_ylabel("'Neither' / 'both' ratio among deep stretches (log scale)")
ax.set_title("B. Mix of deep-stretch types before vs after\nfixing the type-metric bug", fontsize=11)
ax.legend(fontsize=7.5, loc="center right"); ax.grid(axis="y", alpha=0.3)
# Panel C
ax = axes[2]
qs = ["p50", "p90", "p95", "p99"]
rk = "M|simrule|all"
real = DB["real_1000G_random_34kb"][rk]
sims = DB["simulated"]
def simkey(k):
    for kk in sims:
        if kk.split("|")[0] == k: return kk
    raise KeyError(k)
cols = plt.cm.tab10(np.linspace(0, 1, 10))
ax.plot(qs, [real[q] for q in qs], "ko-", lw=3, ms=9, label="Real 1000G AFR, 400 random 34-kb windows (n=%d)" % real["n"])
for i, k in enumerate(keys):
    d = sims[simkey(k)].get(rk)
    if d is None: continue
    ax.plot(qs, [d[q] for q in qs], "o--" if k not in gc else "s-", color=cols[i], lw=1.6, label=lab[k].replace("\n", " "))
for y, t in ((20, "deep threshold 20"), (34.15, "chr10 block D level 34.15")):
    ax.axhline(y, color="gray", lw=1, ls=":"); ax.text(3.02, y, t, fontsize=7.5, va="bottom", ha="right", color="dimgray")
ax.set_ylabel("dbo10: differences per 10 kb between the block and ordinary copies")
ax.set_xlabel("Percentile of genome-wide 34-kb windows")
ax.set_title("C. Genome-wide spread of 34-kb divergence\n(archaic mask, 5-30% block rule)", fontsize=11)
ax.legend(fontsize=7.5, loc="upper left", framealpha=0.92); ax.grid(alpha=0.3)
fig.suptitle("Part 6: real recombination maps, chr10 block D extreme-tail test. Untested hypothesis work; open 1000G data", fontsize=13, y=0.995)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(F5 + "part6_summary.png", dpi=150)
print("wrote", F5 + "part6_summary.png")
