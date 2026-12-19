#!/usr/bin/env python3
"""Summarize Path 1 stretch-length sweep. UNTESTED HYPOTHESIS WORK."""
import json, sys, csv
sys.path.insert(0, '.')
from score_lib import *
C = '../path1_gc_showdown/results/rescore_pyrho_yri_gcfull100_path1tuned_120.json'
conds = [
 ("baseline_250ka_1.5pct", C, 250, 0.015, "pyrho_yri local map", None),
 ("350ka_1.5pct", "results/length_t350ka_1.5pct.json", 350, 0.015, "pyrho_yri local map", None),
 ("350ka_3pct", "results/length_t350ka_3pct.json", 350, 0.03, "pyrho_yri local map", None),
 ("450ka_1.5pct", "results/length_t450ka_1.5pct.json", 450, 0.015, "pyrho_yri local map", None),
 ("450ka_3pct", "results/length_t450ka_3pct.json", 450, 0.03, "pyrho_yri local map", None),
 ("450ka_5pct", "results/length_t450ka_5pct.json", 450, 0.05, "pyrho_yri local map", None),
 ("550ka_1.5pct", "results/length_t550ka_1.5pct.json", 550, 0.015, "pyrho_yri local map", None),
]
def tract_rates(reps, den_only):
    R = []
    for r in reps:
        ok = strict_flags(r); hits = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if not (y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15): continue
            if den_only and y["type_cat"] not in DEN: continue
            t = y.get("tract") if den_only else y.get("tract_any", y.get("tract"))
            if t: hits.append((x["w"], t, y["dbo10"]))
        hits.sort(key=lambda h: h[0])
        if not hits: continue
        cl = [[hits[0]]]
        for h in hits[1:]:
            if h[0] - cl[-1][-1][0] > 2: cl.append([h])
            else: cl[-1].append(h)
        for g in cl:
            t = max(g, key=lambda h: h[2])[1]
            R.append(t["pyrho_cM"] / (t["length_kb"] / 1000.0))
    return R
out = {}
rows = []
for name, fn, tka, fa, mp, _ in conds:
    D = json.load(open(fn)); v = D[list(D)[0]]
    reps = [r for r in v["reps"] if r["rep"] < 36] if name.startswith("baseline") else v["reps"]
    variants = {"reps_used": reps}
    if name.startswith("baseline"):
        variants["all120"] = v["reps"]
    res = {"afr_pulse_ka": tka, "afr_pulse_fraction": fa, "den_pulse": "5% at 350 ka", "ghost_split_ma": 2.75,
           "gene_conversion": "5.9e-8 initiation, 100 bp tract", "recombination": mp}
    for vk, rr in variants.items():
        s = s5.summarize([prep(r) for r in rr], "M")
        e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]
        Ld, Ad, _ = tract_clusters(rr, True); La, Aa, _ = tract_clusters(rr, False)
        rd = tract_rates(rr, True); ra = tract_rates(rr, False)
        res[vk] = {
            "n_reps": len(rr),
            "den_looking_ge34.15_per_genome": round(float(e["ge_den"]), 2), "den_looking_ge34.15_se": round(float(se["ge_den"]), 2),
            "den_looking_ge34.15_f1015_per_genome": round(float(e["ge_den_f1015"]), 2), "den_looking_f1015_se": round(float(se["ge_den_f1015"]), 2),
            "all_types_ge34.15_per_genome": round(float(e["ge_all"]), 1), "all_types_ge34.15_se": round(float(se["ge_all"]), 1),
            "ge_by_type": {k: round(float(e[k]), 1) for k in ("ge_den", "ge_nea", "ge_neither", "ge_both")},
            "deep_ge28_den_looking_per_genome": round(float(e["deep_den"]), 1),
            "raw_den_looking_hit_windows": raw_counts(rr, True), "raw_all_types_hit_windows": raw_counts(rr, False),
            "tracts_den_looking": desc(Ld, Ad), "tracts_all_types": desc(La, Aa),
            "tract_pyrho_cM_per_Mb_median_den": round(float(np.median(rd)), 3) if rd else None,
            "tract_pyrho_cM_per_Mb_median_all": round(float(np.median(ra)), 3) if ra else None,
        }
    out[name] = res
json.dump(out, open('scored_tmp.json', 'w'), indent=1)
for name, res in out.items():
    for vk in [k for k in res if k in ("reps_used", "all120")]:
        q = res[vk]; td = q["tracts_den_looking"]; ta = q["tracts_all_types"]
        print(name, vk, "n", q["n_reps"], "den %.2f+-%.2f f1015 %.2f all %.1f+-%.1f" % (q["den_looking_ge34.15_per_genome"], q["den_looking_ge34.15_se"], q["den_looking_ge34.15_f1015_per_genome"], q["all_types_ge34.15_per_genome"], q["all_types_ge34.15_se"]),
              "| denTr n%d med %s iqr %s" % (td["n_tracts"], td.get("median_kb"), td.get("iqr_kb")), td.get("lengths_kb"),
              "| allTr n%d med %s iqr %s" % (ta["n_tracts"], ta.get("median_kb"), ta.get("iqr_kb")),
              "| rate den/all", q["tract_pyrho_cM_per_Mb_median_den"], q["tract_pyrho_cM_per_Mb_median_all"], "| raw den/all win", q["raw_den_looking_hit_windows"], q["raw_all_types_hit_windows"], q["ge_by_type"])
