#!/usr/bin/env python3
"""Summarize Path 1 constant-recombination (0.411 cM/Mb) check. UNTESTED HYPOTHESIS WORK."""
import json, sys, csv
sys.path.insert(0, '.')
from score_lib import *
conds = [
 ("baseline_250ka_1.5pct_variable_map", "../path1_gc_showdown/results/rescore_pyrho_yri_gcfull100_path1tuned_120.json", 250, 0.015, "pyrho_yri local map (variable)"),
 ("constR0.411_250ka_1.5pct", "results/recomb_c250ka_1.5pct_constR0.411.json", 250, 0.015, "constant 4.11e-9 per bp (0.411 cM/Mb)"),
 ("constR0.411_250ka_3pct", "results/recomb_c250ka_3pct_constR0.411.json", 250, 0.03, "constant 4.11e-9 per bp (0.411 cM/Mb)"),
 ("constR0.411_250ka_3pct_first60reps", "results/recomb_c250ka_3pct_constR0.411.json", 250, 0.03, "constant 4.11e-9 per bp (0.411 cM/Mb)"),
]
def cens(reps, den_only):
    n = 0; c = 0
    for r in reps:
        ok = strict_flags(r)
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if not (y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15): continue
            if den_only and y["type_cat"] not in DEN: continue
            t = y.get("tract") if den_only else y.get("tract_any", y.get("tract"))
            if t:
                n += 1; c += bool(t.get("censored_L") or t.get("censored_R"))
    return n, c
out = {}
for name, fn, tka, fa, mp in conds:
    D = json.load(open(fn)); v = D[list(D)[0]]; rr = v["reps"]
    if name.endswith("first60reps"): rr = [r for r in rr if r["rep"] < 60]
    s = s5.summarize([prep(r) for r in rr], "M"); e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]
    Ld, Ad, _ = tract_clusters(rr, True); La, Aa, _ = tract_clusters(rr, False)
    out[name] = {"afr_pulse_ka": tka, "afr_pulse_fraction": fa, "recombination": mp,
      "sim_params": v.get("params"), "n_reps": len(rr),
      "den_looking_ge34.15": round(float(e["ge_den"]), 2), "den_looking_ge34.15_se": round(float(se["ge_den"]), 2),
      "den_looking_f1015": round(float(e["ge_den_f1015"]), 2), "den_looking_f1015_se": round(float(se["ge_den_f1015"]), 2),
      "all_types_ge34.15": round(float(e["ge_all"]), 1), "all_types_ge34.15_se": round(float(se["ge_all"]), 1),
      "ge_by_type": {k: round(float(e[k]), 1) for k in ("ge_den", "ge_nea", "ge_neither", "ge_both")},
      "raw_den_hit_windows": raw_counts(rr, True), "raw_all_hit_windows": raw_counts(rr, False),
      "tracts_den_looking": desc(Ld, Ad), "tracts_all_types": desc(La, Aa)}
json.dump(out, open("scored_tmp.json", "w"), indent=1)
for k, q in out.items():
    td = q["tracts_den_looking"]; ta = q["tracts_all_types"]
    print(k, "n", q["n_reps"], "den %.2f+-%.2f f1015 %.2f+-%.2f all %.1f+-%.1f" % (q["den_looking_ge34.15"], q["den_looking_ge34.15_se"], q["den_looking_f1015"], q["den_looking_f1015_se"], q["all_types_ge34.15"], q["all_types_ge34.15_se"]),
      "| denTr", td["n_tracts"], td.get("median_kb"), td.get("iqr_kb"), td.get("lengths_kb"), "| allTr", ta["n_tracts"], ta.get("median_kb"), ta.get("iqr_kb"), "| bytype", q["ge_by_type"], "raw", q["raw_den_hit_windows"], q["raw_all_hit_windows"])
