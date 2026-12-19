#!/usr/bin/env python3
"""GD-58 final: merge baseline + audit into results/baseline_10k_and_audit.json and chart. UNTESTED HYPOTHESIS WORK."""
import json, glob, os, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
RES = "/workspace/ghost-dna/catalog/followup6/baseline/results/"
B = json.load(open(RES + "baseline_partial.json"))
A = json.load(open(RES + "audit_scaling.json"))["simulated"]
LEN = B["bp_scanned"]
D = {}
for f in glob.glob(RES + "dense_real_chr*.json"):
    d = json.load(open(f)); D[d["chr"]] = d["windows"]
def clusters(ws):
    n = 0; prev = None
    for w in sorted(ws):
        if prev is None or w - prev > 2: n += 1
        prev = w
    return n
screen = {}
for mode in "MU":
    for rule in ("simrule", "catrule"):
        for scr, fn in (("no_screen", lambda x: True), ("tier1_candidate_screen", lambda x: x["afr10_ooa0"] >= 50 or x["afr08_ooa0"] >= 65)):
            for thr, lab in ((20, "ge20"), (34.15, "ge34.15")):
                c = 0
                for ch, W in D.items():
                    sel = []
                    for x in W:
                        if mode == "M" and x["strict_call"] < 12000: continue
                        y = x[mode]
                        if "dbo10" not in y or not y[rule] or y["f_ooa"] > 0.015: continue
                        if y["dbo10"] >= thr and fn(x): sel.append(x["start"] // 17000)
                    c += clusters(sel)
                screen["%s|%s|%s|%s" % (mode, rule, scr, lab)] = {"clusters_chr19_22": c, "clusters_per_2.8Gb": round(c * 2.8e9 / LEN, 1)}
allw = [x for W in D.values() for x in W]
strict_excluded = sum(1 for x in allw if x["strict_call"] < 12000)
real = B["real_dense_chr19_22"]
# phase
phase = {}
for fn, in [(RES + "phase_switch_summary.json",)]:
    phase.update(json.load(open(fn)))
if os.path.exists(RES + "phase_switch_summary_high.json"):
    phase.update(json.load(open(RES + "phase_switch_summary_high.json")))
# random 400 reference
RR = json.load(open("/workspace/ghost-dna/catalog/followup5/results/dbo_distribution_real_vs_sim.json"))["real_1000G_random_34kb"]
out = {
 "note": "UNTESTED HYPOTHESIS WORK. Real baseline = dense 34-kb windows every 17 kb on 1000G phase 3 chr19-22 (hg19), streamed once per chromosome; blockstats copied from followup5/real_random_windows.py.",
 "data_sources": ["1000 Genomes Phase 3 v5b genotypes (hg19), https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/",
                  "Archaic callable masks: Altai Denisova and Vindija 33.19 FilterBed masks (MPI-EVA), https://cdna.eva.mpg.de/neandertal/Vindija/VCF/",
                  "followup5 600-rep catalog-metric re-scores (rescore_*_600.json)"],
 "download_bytes_this_step": 1087316228,
 "baseline": B,
 "strict_mask_excluded_grid_windows": strict_excluded,
 "real_random_400_reference_followup5": {k: RR[k] for k in RR},
 "cluster_counts_with_and_without_tier1_candidate_screen": screen,
 "real_reference_counts": {"tier1_34kb_deep_ge20": 312, "tier1_34kb_ge34.15": 92, "verified_catalog_deep": 203,
                           "tier1_34kb_deep_chr19_22": B["real_tier1_chr19_22"]},
 "checkA_scaling": A,
 "checkC_phase_switch_errors_pyrho_ragsdale_merger_40reps": phase,
}
json.dump(out, open(RES + "baseline_10k_and_audit.json", "w"), indent=1, default=float)

# ---------------- chart ----------------
fig, ax = plt.subplots(2, 2, figsize=(15, 10))
# panel 1: percentiles
labs = ["p50", "p75", "p90", "p95", "p99"]
a = ax[0, 0]
a.plot(labs, [real["M|simrule|all"][q] for q in labs], "ko-", lw=2.5, label="real 1000G AFR dense chr19-22 (n=%d)" % real["M|simrule|all"]["n"])
rnd = RR["M|simrule|all"]
a.plot(["p50", "p90", "p95", "p99"], [rnd[q] for q in ["p50", "p90", "p95", "p99"]], "ks--", label="real random 400 windows (n=156), followup5")
names = {"pyrho_yri_ragsdale_merger_with_stem_migration": "sim Ragsdale 2023 merger (pyrho)",
         "pyrho_yri_gc_ragsdale_merger_with_stem_migration": "sim Ragsdale merger + gene conversion",
         "pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20": "sim Cousins 2025 (pyrho)",
         "pyrho_yri_ragsdale_continuous_migration": "sim Ragsdale continuous migration"}
for k, nm in names.items():
    d = A[k]["M|blockrule_sim"]["dbo10"]
    a.plot(labs, [d[q] for q in labs], "o-", label=nm)
a.set_ylabel("dbo10 (diffs per 10 kb)"); a.set_title("Masked 34-kb divergence spread, 5-30% block rule"); a.legend(fontsize=8); a.grid(alpha=.3)
# panel 2: deep cluster counts per genome
a = ax[0, 1]
bars = [("real Tier-1 catalog\n(candidate-screened)", 312, "gray"),
        ("real dense, Tier-1\ncandidate screen applied", screen["M|catrule|tier1_candidate_screen|ge20"]["clusters_per_2.8Gb"], "silver"),
        ("real dense, all windows\n(catalog block rule)", screen["M|catrule|no_screen|ge20"]["clusters_per_2.8Gb"], "black"),
        ("real dense, all windows\n(5-30% block rule)", screen["M|simrule|no_screen|ge20"]["clusters_per_2.8Gb"], "dimgray")]
for k, nm in names.items():
    bars.append((nm.replace("sim ", "sim\n"), A[k]["M|blockrule_sim"]["scale_1"]["deep_all"], "tab:blue"))
xs = np.arange(len(bars))
a.bar(xs, [b[1] for b in bars], color=[b[2] for b in bars])
for i, b in enumerate(bars): a.text(i, b[1] + 80, "%.0f" % b[1], ha="center", fontsize=8)
a.set_xticks(xs); a.set_xticklabels([b[0] for b in bars], fontsize=7, rotation=20, ha="right")
a.set_ylabel("deep (dbo10 >= 20) clusters per 2.8 Gb"); a.set_title("deep_all: like-for-like real dense scan vs simulations"); a.grid(alpha=.3, axis="y")
# panel 3: scaling
a = ax[1, 0]
scs = [1.0, 0.95, 0.9, 0.875, 0.85, 0.8]
for k, nm in names.items():
    a.plot([100 * (1 - s) for s in scs], [A[k]["M|blockrule_sim"]["scale_%g" % s]["deep_all"] for s in scs], "o-", label=nm)
a.axhline(screen["M|simrule|no_screen|ge20"]["clusters_per_2.8Gb"], color="k", ls="--", label="real dense deep clusters (5-30%)")
a.axhline(312, color="gray", ls=":", label="real Tier-1 catalog 312")
a.set_xlabel("downward scaling of simulated dbo10 (%)"); a.set_ylabel("deep_all per genome")
a.set_title("Check A: effect of a global downward shift"); a.legend(fontsize=8); a.grid(alpha=.3)
# panel 4: phasing
a = ax[1, 1]
ps = sorted(phase, key=float)
x = [100 * float(p) for p in ps]
a.plot(x, [phase[p]["M"]["deep_all"] for p in ps], "o-", label="deep_all (masked)")
a.plot(x, [phase[p]["M"]["ge_all"] * 10 for p in ps], "s-", label="ge_all (>=34.15) x10")
a2 = a.twinx()
a2.plot(x, [phase[p]["M"]["dbo10"]["p50"] for p in ps], "^--", color="gray", label="p50 dbo10")
a2.set_ylabel("p50 dbo10", color="gray"); a2.set_ylim(0, 20)
a.set_xlabel("switch error rate per heterozygous site in AFR diploids (%)")
a.set_ylabel("clusters per genome (40 reps)")
a.set_title("Check C: simulated phasing switch errors, Ragsdale merger (pyrho)")
a.legend(fontsize=8, loc="center left"); a.grid(alpha=.3)
fig.suptitle("GD-58 real 1000G AFR 34-kb baseline (chr19-22, 13,028 windows) and real-vs-sim pipeline audit - untested hypothesis work", fontsize=11)
fig.tight_layout()
fig.savefig(RES + "baseline_and_audit.png", dpi=110)
print("saved")
for k, v in screen.items(): print(k, v)
