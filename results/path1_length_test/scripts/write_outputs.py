#!/usr/bin/env python3
"""Write summary.tsv, summary.json and chart for the Path 1 stretch-length test. UNTESTED HYPOTHESIS WORK."""
import json, csv
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
S = json.load(open('scored_tmp.json'))
REAL = {"den_looking_ge34.15": 12, "den_looking_f1015": 8, "all_types_verified": 93, "all_types_dense_baseline": 530.7,
        "median_unbroken_kb_34_den_looking": 59.8, "median_unbroken_kb_134_mystery": 60.3,
        "pyrho_yri_tract_cM_per_Mb_median_34": 0.407, "pyrho_yri_tract_cM_per_Mb_median_134": 0.411}
rows = []
def add(name, q, res):
    td = q["tracts_den_looking"]; ta = q["tracts_all_types"]
    rows.append({
        "condition": name, "afr_pulse_ka": res["afr_pulse_ka"], "afr_pulse_pct": round(100 * res["afr_pulse_fraction"], 2),
        "recombination": res["recombination"], "n_reps": q["n_reps"],
        "den_looking_ge34.15": q["den_looking_ge34.15_per_genome"], "den_looking_ge34.15_se": q["den_looking_ge34.15_se"],
        "den_looking_f1015": q["den_looking_ge34.15_f1015_per_genome"],
        "all_types_ge34.15": q["all_types_ge34.15_per_genome"], "all_types_ge34.15_se": q["all_types_ge34.15_se"],
        "den_tract_n": td["n_tracts"], "den_tract_median_kb": td.get("median_kb"), "den_tract_iqr_kb": td.get("iqr_kb"),
        "all_tract_n": ta["n_tracts"], "all_tract_median_kb": ta.get("median_kb"), "all_tract_iqr_kb": ta.get("iqr_kb"),
        "all_tract_median_length_age_yr": ta.get("median_length_age_yr"),
        "all_tract_pyrho_cM_per_Mb_median": q["tract_pyrho_cM_per_Mb_median_all"],
    })
for name, res in S.items():
    add(name + ("_first36reps" if name.startswith("baseline") else ""), res["reps_used"], res)
    if "all120" in res: add(name + "_all120reps", res["all120"], res)
with open('summary.tsv', 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader()
    for r in rows: w.writerow(r)
summary = {
 "status": "UNTESTED HYPOTHESIS. Free local Python simulation only, 0 MB downloaded, no paid APIs.",
 "question": "Why does tuned Path 1 (2.75 Ma ghost, 1.5% into Africans at 250 ka, 5% into Denisovans at 350 ka, full GC 5.9e-8, 100 bp) match the real count (~12) but give unbroken stretches ~2x longer (~139-152 kb) than the real ~60 kb? Do earlier African mixing times close the gap?",
 "method": "Same msprime Path 1 simulator and followup6 scoring pipeline as path1_gc_showdown (pyrho_yri local recombination maps of the same design.json 5-Mb segments, strict+archaic mask, simrule, stratum reweighting, seeds 9000+41*i, full GC 5.9e-8 with 100 bp tracts). New conditions use the first 36 design segments (reps 0-35). Unbroken length = same per-SNP consensus-marker tract definition, one value per stretch cluster. Counts are per 2.8 Gb genome, stratum-reweighted; +/- is 1 SE.",
 "real_targets": REAL,
 "recombination_check": {
   "note": "path1_gc_showdown did not use a constant recombination rate; it used the local pyrho_yri map of each real 5-Mb segment, the same map used to measure the real tract rates.",
   "real_34_den_looking_median_cM_per_Mb": 0.407, "real_134_mystery_median_cM_per_Mb": 0.411,
   "genome_wide_pyrho_yri_mean_cM_per_Mb": 0.858,
   "baseline_250ka_all120_simulated_all_type_tracts_median_cM_per_Mb": S["baseline_250ka_1.5pct"]["all120"]["tract_pyrho_cM_per_Mb_median_all"],
   "constant_rate_condition": "Attempted at 250 ka, 1.5%, constant 4.11e-9 per bp (0.411 cM/Mb) but the run failed immediately (msprime needs sequence_length with a scalar rate). Not rerun, per wrap-up instruction. No empirical-rate condition result."
 },
 "conditions": S,
 "table": rows,
}
json.dump(summary, open('summary.json', 'w'), indent=1)

# chart
plot_rows = [r for r in rows if not r["condition"].endswith("_all120reps")]
labels = []
for r in plot_rows:
    lab = "%d ka\n%.1f%% pulse" % (r["afr_pulse_ka"], r["afr_pulse_pct"])
    if r["condition"].startswith("baseline"): lab = "250 ka\n1.5% pulse\n(baseline)*"
    labels.append(lab)
x = np.arange(len(plot_rows))
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 10.5), sharex=True, gridspec_kw={"height_ratios": [1.25, 1]})

def ibar(ax, xi, med, iqr, color, label):
    if med is None: return
    ax.bar(xi, med, width=0.36, color=color, label=label, zorder=2)
    ax.plot([xi, xi], iqr, color="black", lw=1.4, zorder=3)
    ax.plot([xi - 0.06, xi + 0.06], [iqr[0]] * 2, color="black", lw=1.4, zorder=3)
    ax.plot([xi - 0.06, xi + 0.06], [iqr[1]] * 2, color="black", lw=1.4, zorder=3)

for i, r in enumerate(plot_rows):
    ibar(ax1, x[i] - 0.19, r["all_tract_median_kb"], r["all_tract_iqr_kb"], "#4C78A8", "All stretch types (median, bar = middle half)")
    if r["den_tract_median_kb"] is not None:
        ibar(ax1, x[i] + 0.19, r["den_tract_median_kb"], r["den_tract_iqr_kb"], "#F58518", "Denisovan-looking stretches")
    if r["all_tract_median_kb"] is not None:
        top = max(r["all_tract_iqr_kb"][1], r["all_tract_median_kb"])
        ax1.text(x[i] - 0.19, top + 6, "%.0f kb\n(n=%d)" % (r["all_tract_median_kb"], r["all_tract_n"]), ha="center", va="bottom", fontsize=9)
    if r["den_tract_median_kb"] is not None:
        top = max(r["den_tract_iqr_kb"][1], r["den_tract_median_kb"])
        ax1.text(x[i] + 0.19, top + 6, "%.0f kb\n(n=%d)" % (r["den_tract_median_kb"], r["den_tract_n"]), ha="center", va="bottom", fontsize=9, color="#B35C00")
    else:
        ax1.text(x[i] + 0.19, 3, "none", ha="center", va="bottom", fontsize=8, color="#B35C00")
ax1.axhline(59.8, color="#2E8B57", lw=2, ls="--", zorder=1)
ax1.text(6.45, 215, "Dashed green line:\nreal stretches,\nabout 60 kb", ha="right", va="bottom", color="#2E8B57", fontsize=10, fontweight="bold")
ax1.set_ylabel("Length of unbroken stretch (kb)")
ax1.set_ylim(0, 330)
ax1.set_title("How long are the unbroken ancient stretches?", fontsize=12, loc="left")
h, l = ax1.get_legend_handles_labels()
seen = dict(zip(l, h))
ax1.legend(seen.values(), seen.keys(), loc="upper left", fontsize=9, frameon=False)

vals = [r["den_looking_ge34.15"] for r in plot_rows]; errs = [r["den_looking_ge34.15_se"] for r in plot_rows]
ax2.bar(x - 0.19, vals, width=0.36, color="#F58518", label="Denisovan-looking, very deep (score 34.15+)", zorder=2)
ax2.errorbar(x - 0.19, vals, yerr=errs, fmt="none", ecolor="black", capsize=3, zorder=3)
allv = [r["all_types_ge34.15"] for r in plot_rows]; alle = [r["all_types_ge34.15_se"] for r in plot_rows]
ax2.bar(x + 0.19, allv, width=0.36, color="#4C78A8", label="All stretch types, very deep (score 34.15+)", zorder=2)
ax2.errorbar(x + 0.19, allv, yerr=alle, fmt="none", ecolor="black", capsize=3, zorder=3)
for i, r in enumerate(plot_rows):
    ax2.text(x[i] - 0.19, vals[i] + errs[i] + 8, "%.1f" % vals[i], ha="center", fontsize=9, color="#B35C00") if vals[i] > 0 else ax2.text(x[i] - 0.19, 20, "0", ha="center", fontsize=9, color="#B35C00")
    ax2.text(x[i] + 0.19, allv[i] + alle[i] + 8, "%.0f" % allv[i], ha="center", fontsize=9)
ax2.axhline(12, color="#2E8B57", lw=2, ls="--")
ax2.text(3.5, 385, "Dashed green line: real Denisovan-looking count = 12", ha="center", va="bottom", color="#2E8B57", fontsize=10, fontweight="bold")
ax2.set_ylabel("Stretches per genome")
ax2.set_ylim(0, 420)
ax2.set_title("How many very deep ancient stretches survive?", fontsize=12, loc="left")
ax2.legend(loc="upper left", fontsize=9, frameon=False)
ax2.set_xticks(x); ax2.set_xticklabels(labels, fontsize=10)
fig.text(0.01, 0.005, "*Baseline bars use the same first 36 segments as the new runs; the full 120-segment baseline gave 12.4 Denisovan-looking stretches,\nmedian 152 kb (n=3) for Denisovan-looking stretches and 139 kb (n=64) for all types.  'none' = no Denisovan-looking stretch was simulated.  Error bars: middle half of\nstretch lengths (top), 1 SE (bottom).", fontsize=8)
ax2.set_xlabel("When the ghost group mixed into Africans, and how much DNA it gave (full DNA copying 5.9e-8, 100 bp; 36 simulated 5-Mb segments each)")
fig.suptitle("Path 1 length test: earlier mixing shortens stretches only partly, and Denisovan-looking stretches vanish\nUntested hypothesis — open data only", fontsize=13)
fig.tight_layout(rect=[0, 0.045, 1, 0.95])
fig.savefig('path1_length_test.png', dpi=130)
print("ok")
