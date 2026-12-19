#!/usr/bin/env python3
"""Write summary.json, summary.tsv and chart for the Path 1 hotspot / gene-conversion length-gap check. UNTESTED HYPOTHESIS WORK."""
import json, sys, csv
sys.path.insert(0, ".")
from summarize import score_file
OBS = {"shortread_all34_same_people_kb": 64.59, "longread_all34_kb": 70.32,
       "shortread_ultra12_same_people_kb": 67.59, "longread_ultra12_kb": 79.3,
       "shortread_all34_all_people_kb": 59.75}
B = "../path1_recomb_check/results/"
conds = [
 ("baseline_locked_constR0.411_fullGC5.9e-8_100bp", "1.5", B+"recomb_c250ka_1.5pct_constR0.411.json", "constant 0.411 cM/Mb", "5.9e-8, 100 bp (locked baseline)"),
 ("baseline_locked_constR0.411_fullGC5.9e-8_100bp", "3.0", B+"recomb_c250ka_3pct_constR0.411.json", "constant 0.411 cM/Mb", "5.9e-8, 100 bp (locked baseline)"),
 ("constR0.411_noGC", "1.5", "results/gc_const_nogc_1.5pct.json", "constant 0.411 cM/Mb", "none"),
 ("constR0.411_noGC", "3.0", "results/gc_const_nogc_3pct.json", "constant 0.411 cM/Mb", "none"),
 ("constR0.411_GC2e-8_300bp", "1.5", "results/gc_const_gc2e8t300_1.5pct.json", "constant 0.411 cM/Mb", "2e-8, 300 bp"),
 ("constR0.411_GC2e-8_300bp", "3.0", "results/gc_const_gc2e8t300_3pct.json", "constant 0.411 cM/Mb", "2e-8, 300 bp"),
 ("empirical_locus_map_noGC", "1.5", "results/gc_locus_nogc_1.5pct.json", "pyrho YRI map, 5-Mb segments centred on the 34 stretches", "none"),
 ("empirical_locus_map_noGC", "3.0", "results/gc_locus_nogc_3pct.json", "pyrho YRI map, 5-Mb segments centred on the 34 stretches", "none"),
 ("empirical_locus_map_GC2e-8_300bp", "1.5", "results/gc_locus_gc2e8t300_1.5pct.json", "pyrho YRI map, 5-Mb segments centred on the 34 stretches", "2e-8, 300 bp"),
 ("empirical_locus_map_GC2e-8_300bp", "3.0", "results/gc_locus_gc2e8t300_3pct.json", "pyrho YRI map, 5-Mb segments centred on the 34 stretches", "2e-8, 300 bp"),
]
res = {}
for name, pct, fn, mp, gc in conds:
    q = score_file(fn); q["afr_pulse_pct"] = float(pct); q["recombination"] = mp; q["gene_conversion"] = gc; q["source_file"] = fn
    res["%s_%spct" % (name, pct)] = q
flank = json.load(open("empirical_flank_maps.json"))
flank_s = {m: {k: v for k, v in s.items() if not k.startswith("median_profile")} for m, s in flank["maps"].items()}
out = {
 "status": "UNTESTED HYPOTHESIS. Free local Python (msprime 1.4.5) only; 0 MB downloaded; no paid APIs.",
 "question": "Do real flanking recombination maps around the 34 Denisovan-matching stretches plus non-crossover gene conversion close the ~1.5-2x tract-length gap of the 250 ka single-pulse Path 1 ghost model?",
 "important_note": "The locked baseline in path1_recomb_check (medians 114-121 kb) already INCLUDED full gene conversion (5.9e-8 initiation, 100 bp tracts); it was not a no-gene-conversion run. The no-gene-conversion runs here are new.",
 "method": "Same Path 1 demography (ghost split 2.75 Ma, 5% into Denisovans at 350 ka, African pulse at 250 ka, ghost Ne 5000, 29 yr/generation), mutation rate 1.25e-8, 1,322 AFR + 2,992 OOA + 1 Denisovan + 3 Neanderthal haplotypes, 5-Mb segments, archaic joint mask + 1000G strict mask, simrule, stratum reweighting, and per-SNP consensus-marker unbroken-tract caller (marker = majority allele differs between deep and ordinary African groups, clusters with gaps <= 5 kb) as path1_recomb_check. Constant-rate conditions reuse the same design.json segments and seeds 9000+41*i (120 reps). Empirical conditions simulate 5-Mb segments centred on each of the 34 stretches (pyrho YRI GRCh38 map, Spence & Song 2019) x 6 seeds = 204 reps; strata assigned by the followup4 cold-fraction rule. TRUE ghost tract = genomic span where a carrier haplotype descends from a lineage that moved AFR -> GHOST at the 250 ka pulse (recorded migrations), pieces joined across gaps <= 5 kb (same gap rule as the caller); median over the carrier haplotypes of the called stretch. Strict pieces (gap 0) are also given; with gene conversion these are short fragments (~13-14 kb) because conversion copies short patches in and out.",
 "observed": OBS,
 "empirical_flank_profiles_summary": flank_s,
 "conditions": res,
 "not_run": ["constant 0.411 + gene conversion 4e-8/300 bp", "empirical locus map + gene conversion 4e-8/300 bp", "empirical locus map + locked full gene conversion 5.9e-8/100 bp", "true-tract measurement on the locked baseline files (they were simulated without recorded migrations)"],
}
json.dump(out, open("summary.json", "w"), indent=1)
cols = ["condition", "pulse_pct", "recombination", "gene_conversion", "n_reps", "den_looking_ge34.15", "den_looking_ge34.15_se", "den_looking_f1015", "all_types_ge34.15",
        "den_tract_n", "den_caller_median_kb", "den_true_span_median_kb", "all_tract_n", "all_caller_median_kb", "all_caller_boot95", "all_true_tract_n", "all_true_span_median_kb", "all_true_span_boot95",
        "all_caller_over_LR_all34", "all_caller_over_LR_ultra12", "all_caller_over_SR_all34_64.59", "all_true_over_LR_all34", "all_true_over_LR_ultra12", "den_caller_over_LR_all34", "den_caller_over_LR_ultra12"]
with open("summary.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(cols)
    for k, q in res.items():
        d = q["den_looking"]; a = q["all_types"]
        g = lambda x, key: x.get(key, "")
        ac = a["caller_measured"].get("median_kb"); at = a["true_ghost_span_gap5kb"].get("median_kb")
        w.writerow([k, q["afr_pulse_pct"], q["recombination"], q["gene_conversion"], q["n_reps"], q["den_looking_ge34.15"], q["den_looking_ge34.15_se"], q["den_looking_f1015"], q["all_types_ge34.15"],
            d["caller_measured"]["n"], g(d["caller_measured"], "median_kb"), g(d["true_ghost_span_gap5kb"], "median_kb"),
            a["caller_measured"]["n"], ac, a["caller_measured"].get("median_boot95", ""), a["true_ghost_span_gap5kb"]["n"], at if at else "", a["true_ghost_span_gap5kb"].get("median_boot95", ""),
            g(a, "caller_median_over_longread_all34"), g(a, "caller_median_over_longread_ultra12"), round(ac / 64.59, 2) if ac else "",
            g(a, "true_span_median_over_longread_all34"), g(a, "true_span_median_over_longread_ultra12"),
            g(d, "caller_median_over_longread_all34"), g(d, "caller_median_over_longread_ultra12")])

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
groups = ["baseline_locked_constR0.411_fullGC5.9e-8_100bp", "constR0.411_noGC", "constR0.411_GC2e-8_300bp", "empirical_locus_map_noGC", "empirical_locus_map_GC2e-8_300bp"]
labels = ["Locked baseline\nfixed 0.411 cM/Mb\nfull copying 5.9e-8\n(100 bp)", "Fixed 0.411 cM/Mb\nno copying", "Fixed 0.411 cM/Mb\ncopying 2e-8\n(300 bp)", "Real map at the\n34 stretches\nno copying", "Real map at the\n34 stretches\ncopying 2e-8 (300 bp)"]
fig, axes = plt.subplots(1, 2, figsize=(15, 6.8), sharey=True)
for ax, pct in zip(axes, ("1.5", "3.0")):
    xs = np.arange(len(groups)); wd = 0.36
    for j, (grp, col, lab) in enumerate((("caller_measured", "#3b6fb6", "Caller-measured length (same caller as real data)"), ("true_ghost_span_gap5kb", "#e08a2e", "True ghost-derived span (from recorded ancestry)"))):
        for i, gname in enumerate(groups):
            q = res["%s_%spct" % (gname, pct)]["all_types"][grp]
            if q["n"] == 0: continue
            x = xs[i] + (j - 0.5) * wd
            lo, hi = q["median_boot95"]
            ax.bar(x, q["median_kb"], wd * 0.92, color=col, label=(lab if ((j == 0 and i == 0) or (j == 1 and i == 1)) else None), zorder=2)
            ax.errorbar(x, q["median_kb"], yerr=[[max(0, q["median_kb"] - lo)], [max(0, hi - q["median_kb"])]], color="k", capsize=3, lw=1, zorder=3)
            ax.text(x, q["median_kb"] + (hi - q["median_kb"]) + 3, "n=%d" % q["n"], ha="center", va="bottom", fontsize=8, color="k", zorder=4)
    for y, c, t in ((64.59, "#555555", "observed short-read, all 34: 64.6 kb"), (70.32, "#2a9d3a", "observed long-read, all 34: 70.3 kb"),
                    (67.59, "#999999", "observed short-read, 12 ultra-deep: 67.6 kb"), (79.3, "#b03030", "observed long-read, 12 ultra-deep: 79.3 kb")):
        ax.axhline(y, color=c, ls="--", lw=1.3, zorder=1, label=t if pct == "1.5" else None)
        pass
    ax.set_xticks(xs); ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_title("250 ka ghost pulse, %s%%" % pct)
    ax.set_ylim(0, 195); ax.grid(axis="y", alpha=0.3, zorder=0)
axes[0].set_ylabel("Median length of simulated ultra-deep Africa-only stretches, all types (kb)")
h_, l_ = axes[0].get_legend_handles_labels()
axes[0].legend(h_, l_, loc="upper left", fontsize=8, ncol=2)
fig.suptitle("Path 1 ghost model: real flanking recombination maps + short-patch copying vs observed stretch lengths\n(untested hypothesis; bars = median, whiskers = bootstrap 95% range of the median)", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig("path1_gc_hotspot_check.png", dpi=150)
print(open("summary.tsv").read())
