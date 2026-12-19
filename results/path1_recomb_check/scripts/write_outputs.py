#!/usr/bin/env python3
"""Write summary.tsv, summary.json and chart for the Path 1 shuffling-speed check. UNTESTED HYPOTHESIS WORK."""
import json, csv
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
S = json.load(open("scored_tmp.json"))
REAL = {"den_looking_ge34.15": 12, "den_looking_f1015": 8, "median_unbroken_kb_34_den_looking": 59.8,
        "median_unbroken_kb_134_mystery": 60.3, "real_catalog_median_pyrho_cM_per_Mb": 0.411}
order = [("baseline_250ka_1.5pct_variable_map", "250 ka, 1.5% mix\nvariable local map\n(baseline, 120 reps)"),
         ("constR0.411_250ka_1.5pct", "250 ka, 1.5% mix\nfixed 0.411 cM/Mb\n(120 reps)"),
         ("constR0.411_250ka_3pct", "250 ka, 3% mix\nfixed 0.411 cM/Mb\n(120 reps)")]
rows = []
for k, q in S.items():
    td = q["tracts_den_looking"]; ta = q["tracts_all_types"]
    rows.append({"condition": k, "afr_pulse_ka": q["afr_pulse_ka"], "afr_pulse_pct": round(100*q["afr_pulse_fraction"], 2),
      "recombination": q["recombination"], "n_reps": q["n_reps"],
      "den_looking_ge34.15": q["den_looking_ge34.15"], "den_looking_ge34.15_se": q["den_looking_ge34.15_se"],
      "den_looking_f1015": q["den_looking_f1015"], "den_looking_f1015_se": q["den_looking_f1015_se"],
      "all_types_ge34.15": q["all_types_ge34.15"], "all_types_ge34.15_se": q["all_types_ge34.15_se"],
      "den_tract_n": td["n_tracts"], "den_tract_median_kb": td.get("median_kb"), "den_tract_iqr_kb": td.get("iqr_kb"),
      "all_tract_n": ta["n_tracts"], "all_tract_median_kb": ta.get("median_kb"), "all_tract_iqr_kb": ta.get("iqr_kb")})
with open("summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader()
    for r in rows: w.writerow(r)
summary = {
 "status": "UNTESTED HYPOTHESIS. Free local Python simulation only, 0 MB downloaded, no paid APIs.",
 "question": "Does locking recombination to the real catalog median (0.411 cM/Mb) instead of the variable pyrho_yri map (where simulated stretches landed in slower ~0.19-0.27 cM/Mb spots) close the ~2x unbroken-length gap, and/or produce Denisovan-looking stretches in the 10-15% frequency band?",
 "method": "Same msprime Path 1 simulator and scoring as path1_gc_showdown and path1_length_test: ghost split 2.75 Ma, 5% into Denisovans at 350 ka, African pulse at 250 ka, full gene conversion 5.9e-8 initiation with 100 bp tracts, mutation rate 1.25e-8, same design.json 5-Mb segments and seeds 9000+41*i, same strict+archaic mask, simrule, stratum reweighting and per-SNP consensus-marker unbroken-tract definition. Only change: recombination_rate = 4.11e-9 per bp with sequence_length = 5,000,000. Callable masks still come from the real segments. Counts are per 2.8 Gb genome, stratum-reweighted; +/- is 1 SE. Unbroken-tract cM and length-age fields in the raw files are still read from the pyrho_yri map of the segment coordinates, so they do not describe the simulated constant rate; physical length in kb is unaffected.",
 "real_targets": REAL,
 "conditions": S,
 "table": rows,
 "notes": [
   "One earlier launch of the 1.5% run omitted the constant-rate argument and silently reran the variable map; it was discarded (renamed INVALID) and rerun with the constant rate. Saved params confirm const_recomb_rate_per_bp = 4.11e-9 for both kept runs.",
   "The 3% condition was run with 120 replicates (not 60) since runtime allowed it; the first-60 subset is also reported."]}
json.dump(summary, open("summary.json", "w"), indent=1)

labels = [l for _, l in order]; Q = [S[k] for k, _ in order]
x = np.arange(3)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10.5, 11), gridspec_kw={"height_ratios": [1.15, 1]})
def ibar(ax, xi, med, iqr, color, label):
    ax.bar(xi, med, width=0.34, color=color, label=label, zorder=2)
    ax.plot([xi, xi], iqr, color="black", lw=1.4, zorder=3)
    for yy in iqr: ax.plot([xi-0.05, xi+0.05], [yy, yy], color="black", lw=1.4, zorder=3)
for i, q in enumerate(Q):
    ta = q["tracts_all_types"]; td = q["tracts_den_looking"]
    ibar(ax1, x[i]-0.18, ta["median_kb"], ta["iqr_kb"], "#4C78A8", "All stretch types (median; line = middle half)")
    ibar(ax1, x[i]+0.18, td["median_kb"], td["iqr_kb"], "#F58518", "Denisovan-looking stretches")
    ax1.text(x[i]-0.18, max(ta["iqr_kb"][1], ta["median_kb"])+5, "%.0f kb\n(n=%d)" % (ta["median_kb"], ta["n_tracts"]), ha="center", va="bottom", fontsize=9)
    ax1.text(x[i]+0.18, max(td["iqr_kb"][1], td["median_kb"])+5, "%.0f kb\n(n=%d)" % (td["median_kb"], td["n_tracts"]), ha="center", va="bottom", fontsize=9, color="#B35C00")
ax1.axhline(59.8, color="#2E8B57", lw=2, ls="--", zorder=1)
ax1.text(-0.45, 216, "Dashed green line: real stretches, about 60 kb", ha="left", va="bottom", color="#2E8B57", fontsize=10, fontweight="bold")
ax1.set_ylabel("Length of unbroken stretch (kb)")
ax1.set_ylim(0, 240)
ax1.set_xticks(x); ax1.set_xticklabels(labels, fontsize=10)
ax1.set_title("How long are the unbroken ancient stretches?  (still about 1.7-2x too long)", fontsize=12, loc="left")
h, l = ax1.get_legend_handles_labels(); seen = dict(zip(l, h))
ax1.legend(seen.values(), seen.keys(), loc="upper right", fontsize=9, frameon=False)

bw = 0.26
series = [("den_looking_ge34.15", "den_looking_ge34.15_se", -bw, "#F58518", "Denisovan-looking, very deep (score 34.15+)"),
          ("den_looking_f1015", "den_looking_f1015_se", 0.0, "#E45756", "Denisovan-looking, in the 10-15% frequency band"),
          ("all_types_ge34.15", "all_types_ge34.15_se", bw, "#4C78A8", "All stretch types, very deep (score 34.15+)")]
for key, sek, off, col, lab in series:
    vals = [q[key] for q in Q]; errs = [q[sek] for q in Q]
    ax2.bar(x+off, vals, width=bw, color=col, label=lab, zorder=2)
    ax2.errorbar(x+off, vals, yerr=errs, fmt="none", ecolor="black", capsize=3, zorder=3)
    for i in range(3):
        ax2.text(x[i]+off, (vals[i]+errs[i]+14) if vals[i] > 0 else 42, "%.1f" % vals[i], ha="center", fontsize=9)
ax2.axhline(12, color="#2E8B57", lw=2, ls="--")
ax2.axhline(8, color="#7B4FA0", lw=1.6, ls=":")
ax2.text(-0.45, 560, "Dashed green: real Denisovan-looking count = 12     Dotted purple: real count in 10-15% band = 8", ha="left", va="bottom", fontsize=9.5, fontweight="bold", color="#333333")
ax2.set_ylabel("Stretches per genome")
ax2.set_ylim(0, 620)
ax2.set_xticks(x); ax2.set_xticklabels(labels, fontsize=10)
ax2.set_title("How many very deep ancient stretches survive?  (error bars = 1 SE)", fontsize=12, loc="left")
ax2.legend(loc="upper left", bbox_to_anchor=(0.0, 0.93), fontsize=9, frameon=False)
fig.suptitle("Path 1 shuffling-speed check: fixed real rate 0.411 cM/Mb shortens stretches only partly\nUntested hypothesis — open data only", fontsize=13)
fig.text(0.01, 0.005, "Path 1: ghost split 2.75 Ma, 5% into Denisovans at 350 ka, mix into Africans at 250 ka; full DNA copying 5.9e-8, 100 bp tracts.\nTop panel lines: middle half (IQR) of stretch lengths; n = number of measured stretches. Same 120 segments and scoring as the baseline.", fontsize=8)
fig.tight_layout(rect=[0, 0.035, 1, 0.95])
fig.savefig("path1_recomb_check.png", dpi=130)
print("ok")
