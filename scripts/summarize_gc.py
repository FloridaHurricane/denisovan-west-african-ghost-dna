#!/usr/bin/env python3
"""GD-59: summarize GC-sensitivity runs with the followup5 strict+archaic mask, sim block rule, fixed catalog metric,
plus strict-masked genome-wide dbo10 percentiles. Reads followup5 results read-only. UNTESTED HYPOTHESIS WORK."""
import json, glob, os, sys, collections
sys.dont_write_bytecode = True
import numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/"; F6 = "/workspace/ghost-dna/catalog/followup6/"
src = open(F5 + "summarize5.py").read(); s5 = type(sys)("s5"); exec(src[:src.index("out = {}")], s5.__dict__)
S = np.load(F5 + "maps/strict_mask_hg38_intervals.npz")
def cumfun(ch):
    iv = S[ch]; s = iv[:, 0].astype(np.int64); e = iv[:, 1].astype(np.int64)
    cs = np.concatenate([[0], np.cumsum(e - s)])
    def cum(x):
        i = np.searchsorted(s, x, side="right"); out = cs[i].copy(); j = i - 1; m = j >= 0
        out[m] -= np.maximum(0, e[j[m]] - x[m]); return out
    return cum
CUM = {ch: cumfun(ch) for ch in S.files}
def strict_flags(rep):
    W = np.array([x["w"] for x in rep["windows"]], dtype=np.int64)
    if not len(W): return {}
    A = rep["start"] + W * 17000
    sc = CUM[rep["chr"]](A + 34000) - CUM[rep["chr"]](A)
    return {int(w): bool(c >= 12000) for w, c in zip(W, sc)}
def prep(rep):
    ok = strict_flags(rep); ws = []
    for x in rep["windows"]:
        if "M" not in x or not ok.get(x["w"], False): continue
        y = x["M"]
        if not y["simrule"]: continue
        ws.append({"w": x["w"], "rate": x.get("rate"), "M": dict(y, type=y["type_cat"])})
    return dict(rep, windows=ws)
def dbo_stats(reps):
    vals = []; nominal = 0
    for r in reps:
        nominal += 5000000 // 17000 - 1
        ok = strict_flags(r)
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if y["simrule"]: vals.append(y["dbo10"])
    v = np.asarray(vals, float)
    d = {"n": int(len(v))}
    for q in (50, 90, 95, 99): d["p%d" % q] = round(float(np.percentile(v, q)), 2)
    d["max"] = round(float(v.max()), 2); d["frac_ge20"] = round(float((v >= 20).mean()), 4); d["frac_ge34.15"] = round(float((v >= 34.15).mean()), 5)
    d["counted_fraction_of_nominal"] = round(len(v) / nominal, 4)
    return d
RUNS = [
 ("pyrho_yri_ragsdale_merger_with_stem_migration", F5 + "results/rescore_pyrho_yri_ragsdale_merger_with_stem_migration_600.json", "Ragsdale 2023 merger, no GC"),
 ("pyrho_yri_gcquarter_ragsdale_merger_with_stem_migration", F6 + "results/rescore_pyrho_yri_gcquarter_ragsdale_merger_with_stem_migration_600.json", "Ragsdale 2023 merger, quarter GC 1.5e-8"),
 ("pyrho_yri_gchalf_ragsdale_merger_with_stem_migration", F6 + "results/rescore_pyrho_yri_gchalf_ragsdale_merger_with_stem_migration_600.json", "Ragsdale 2023 merger, half GC 3.0e-8"),
 ("pyrho_yri_gc_ragsdale_merger_with_stem_migration", F5 + "results/rescore_pyrho_yri_gc_ragsdale_merger_with_stem_migration_600.json", "Ragsdale 2023 merger, full GC 5.9e-8"),
 ("pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20", F5 + "results/rescore_pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20_600.json", "Cousins 2025, no GC"),
 ("pyrho_yri_gcfull_cousins2025_structured_split1.5Ma_merge290ka_80_20", F6 + "results/rescore_pyrho_yri_gcfull_cousins2025_structured_split1.5Ma_merge290ka_80_20_600.json", "Cousins 2025, full GC 5.9e-8"),
]
runs = {}
for key, fn, lab in RUNS:
    if not os.path.exists(fn): print("missing", fn); continue
    D = json.load(open(fn)); model = list(D)[0]; v = D[model]
    s = s5.summarize([prep(r) for r in v["reps"]], "M")
    runs[key] = {"label": lab, "model": model, "n_reps": v["n_reps"], "gc": v.get("gc"), "source": fn.replace("/workspace/ghost-dna/", ""),
                 "masked_archaic_plus_strict|blockrule_sim|catalog_metric": s,
                 "dbo10_M_strict_simrule": dbo_stats(v["reps"])}
    del D
real_dbo = json.load(open(F5 + "results/dbo_distribution_real_vs_sim.json"))["real_1000G_random_34kb"]["M|simrule|all"]
real = {"verified_catalog": {"deep": {"den": 34, "nea": 20, "neither": 134, "both": 15, "all": 203},
                             "ge34.15": {"den": 12, "nea": 4, "neither": 70, "both": 7, "all": 93}, "den_f1015": 8},
        "tier1_style_34kb": json.load(open(F5 + "results/summary5_final_rescore.json"))["real_tier1_style_34kb"],
        "dbo10_random_windows_M_simrule": real_dbo}
json.dump({"note": "UNTESTED HYPOTHESIS WORK. Map pyrho_yri. Metric masked_archaic_plus_strict|blockrule_sim|catalog_metric; counts per genome (2.8 Gb, stratum-reweighted). GC tract 100 bp.",
           "real_1000G_AFR": real, "runs": runs}, open(F6 + "results/gc_sensitivity_summary.json", "w"), indent=1)
print("real verified: deep 203 (D34 N20 nei134 both15) ne/bo 8.93 | ge 93 den 12 f1015 8 | dbo", {k: real_dbo[k] for k in ('p50','p99','max','frac_ge20','frac_ge34.15')})
for k, o in runs.items():
    s = o["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]; e = s["per_genome_2.8Gb_reweighted"]; d = o["dbo10_M_strict_simrule"]
    print("%-40s reps %d gc %s | deep_all %.0f | D/N/nei/both %.1f/%.1f/%.0f/%.0f | ne/bo %s | ge_all %.1f ge_den %.2f f1015 %.2f | max %.1f | p50 %.2f p99 %.2f ge20 %.4f ge34 %.5f" % (
        o["label"], o["n_reps"], o["gc"], e["deep_all"], e["deep_den"], e["deep_nea"], e["deep_neither"], e["deep_both"], s["ratios"]["deep_neither_over_both"],
        e["ge_all"], e["ge_den"], e["ge_den_f1015"], s["max_dbo10_africa_only"], d["p50"], d["p99"], d["frac_ge20"], d["frac_ge34.15"]))
