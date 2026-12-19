#!/usr/bin/env python3
"""Summarize the Path 1 hotspot / gene-conversion length-gap check. UNTESTED HYPOTHESIS WORK."""
import json, sys, os, csv
sys.path.insert(0, ".")
from score_lib import *
R = "results/"
OBS = {"longread_all34_kb": 70.32, "longread_ultra12_kb": 79.3, "shortread_all34_same_people_kb": 64.59,
       "shortread_ultra12_same_people_kb": 67.59, "shortread_all34_all_people_kb": 59.75}

def clusters_full(reps, den_only):
    """Same clustering as score_lib.tract_clusters; returns caller length, true span (gap<=5kb), true strict pieces (gap 0)."""
    out = {"caller": [], "true5": [], "true0": [], "cov": []}
    for r in reps:
        ok = strict_flags(r); hits = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if not (y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15): continue
            if den_only and y["type_cat"] not in DEN: continue
            key = "tract" if den_only else ("tract" if "tract" in y else "tract_any")
            if key in y: hits.append((x["w"], y[key], y["dbo10"], y.get("true_tract")))
            elif "tract_any" in y: hits.append((x["w"], y["tract_any"], y["dbo10"], y.get("true_tract")))
        hits.sort(key=lambda t: t[0])
        if not hits: continue
        cl = [[hits[0]]]
        for h in hits[1:]:
            if h[0] - cl[-1][-1][0] > 2: cl.append([h])
            else: cl[-1].append(h)
        for g in cl:
            b = max(g, key=lambda h: h[2])
            out["caller"].append(b[1]["length_kb"])
            tt = b[3]
            if tt:
                if tt["gap5000"]["median_kb"] is not None:
                    out["true5"].append(tt["gap5000"]["median_kb"]); out["cov"].append(tt["gap5000"]["median_ghost_coverage"])
                if tt["gap0"]["median_kb"] is not None: out["true0"].append(tt["gap0"]["median_kb"])
    return {k: np.array(v, float) for k, v in out.items()}

def med(a):
    if len(a) == 0: return {"n": 0}
    rng = np.random.default_rng(1)
    bs = [np.median(rng.choice(a, len(a))) for _ in range(2000)] if len(a) > 1 else [a[0]]
    return {"n": int(len(a)), "median_kb": round(float(np.median(a)), 1),
            "median_boot95": [round(float(np.percentile(bs, 2.5)), 1), round(float(np.percentile(bs, 97.5)), 1)],
            "iqr_kb": [round(float(np.percentile(a, 25)), 1), round(float(np.percentile(a, 75)), 1)]}

def score_file(fn):
    D = json.load(open(fn)); v = D[list(D)[0]]; rr = v["reps"]
    s = s5.summarize([prep(r) for r in rr], "M"); e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]
    cd = clusters_full(rr, True); ca = clusters_full(rr, False)
    q = {"n_reps": len(rr), "gc": v.get("gc"), "params": v.get("params"), "elapsed_sec": v.get("elapsed_sec"),
         "den_looking_ge34.15": round(float(e["ge_den"]), 2), "den_looking_ge34.15_se": round(float(se["ge_den"]), 2),
         "den_looking_f1015": round(float(e["ge_den_f1015"]), 2), "den_looking_f1015_se": round(float(se["ge_den_f1015"]), 2),
         "all_types_ge34.15": round(float(e["ge_all"]), 1), "all_types_ge34.15_se": round(float(se["ge_all"]), 1),
         "ge_by_type": {k: round(float(e[k]), 1) for k in ("ge_den", "ge_nea", "ge_neither", "ge_both")},
         "den_looking": {"caller_measured": med(cd["caller"]), "true_ghost_span_gap5kb": med(cd["true5"]), "true_ghost_strict_pieces_gap0": med(cd["true0"])},
         "all_types": {"caller_measured": med(ca["caller"]), "true_ghost_span_gap5kb": med(ca["true5"]), "true_ghost_strict_pieces_gap0": med(ca["true0"])}}
    if len(ca["cov"]): q["all_types"]["median_ghost_coverage_within_true_span"] = round(float(np.median(ca["cov"])), 3)
    for grp in ("den_looking", "all_types"):
        c = q[grp]["caller_measured"].get("median_kb")
        if c:
            q[grp]["caller_median_over_longread_all34"] = round(c / OBS["longread_all34_kb"], 2)
            q[grp]["caller_median_over_longread_ultra12"] = round(c / OBS["longread_ultra12_kb"], 2)
        t = q[grp]["true_ghost_span_gap5kb"].get("median_kb")
        if t:
            q[grp]["true_span_median_over_longread_all34"] = round(t / OBS["longread_all34_kb"], 2)
            q[grp]["true_span_median_over_longread_ultra12"] = round(t / OBS["longread_ultra12_kb"], 2)
    return q

if __name__ == "__main__":
    out = {}
    for fn in sys.argv[1:]:
        q = score_file(fn); out[os.path.basename(fn)] = q
        d = q["den_looking"]; a = q["all_types"]
        print(os.path.basename(fn), "n", q["n_reps"], "den %.2f+-%.2f f1015 %.2f all %.1f" % (q["den_looking_ge34.15"], q["den_looking_ge34.15_se"], q["den_looking_f1015"], q["all_types_ge34.15"]),
              "| den caller", d["caller_measured"].get("n"), d["caller_measured"].get("median_kb"), "true5", d["true_ghost_span_gap5kb"].get("median_kb"),
              "| all caller", a["caller_measured"].get("n"), a["caller_measured"].get("median_kb"), a["caller_measured"].get("median_boot95"), "true5", a["true_ghost_span_gap5kb"].get("median_kb"), "true0", a["true_ghost_strict_pieces_gap0"].get("median_kb"), flush=True)
    json.dump(out, open("scored_tmp.json", "w"), indent=1)
