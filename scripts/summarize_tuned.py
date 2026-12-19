#!/usr/bin/env python3
"""Summarize tuned Path 1 confirmation (1.5% AFR at 250 ka, Full GC, 100 bp and 300 bp tracts).
Same strict+archaic mask, simrule, catalog metric and stratum reweighting as followup6/summarize_gc.py.
UNTESTED HYPOTHESIS WORK."""
import json, sys
sys.dont_write_bytecode = True
import numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/"
OUT = "/workspace/ghost-dna/catalog/path1_gc_showdown/"
RES = OUT + "results/"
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
DEN = ("Den", "DenLean")
def tract_clusters(reps, den_only, key):
    L_ = []; A_ = []
    for r in reps:
        ok = strict_flags(r); hits = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if not (y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15): continue
            if den_only and y["type_cat"] not in DEN: continue
            if key in y: hits.append((x["w"], y[key], y["dbo10"]))
        hits.sort(key=lambda t: t[0])
        if not hits: continue
        cl = [[hits[0]]]
        for h in hits[1:]:
            if h[0] - cl[-1][-1][0] > 2: cl.append([h])
            else: cl[-1].append(h)
        for g in cl:
            # peak dbo10 window in cluster
            best = max(g, key=lambda h: h[2])[1]
            L_.append(best["length_kb"])
            if best["length_age_yr"] is not None: A_.append(best["length_age_yr"])
    if not L_: return {"n_clusters": 0}
    L_ = np.array(L_); A_ = np.array(A_)
    return {"n_clusters": int(len(L_)),
            "length_kb_median": round(float(np.median(L_)), 1),
            "length_kb_iqr": [round(float(np.percentile(L_, 25)), 1), round(float(np.percentile(L_, 75)), 1)],
            "length_age_yr_median": round(float(np.median(A_)), 0) if len(A_) else None,
            "length_age_yr_iqr": [round(float(np.percentile(A_, 25)), 0), round(float(np.percentile(A_, 75)), 0)] if len(A_) else None,
            "lengths_kb": [round(float(v), 2) for v in L_]}

def score(fn, den_key):
    D = json.load(open(fn)); v = D[list(D)[0]]
    s = s5.summarize([prep(r) for r in v["reps"]], "M")
    e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]
    return {
        "label": v.get("label"), "n_reps": v["n_reps"], "gc": v.get("gc"), "params": v.get("params"),
        "elapsed_sec": v.get("elapsed_sec"),
        "per_genome": {k: e[k] for k in e}, "per_genome_se": {k: se[k] for k in se},
        "ratios": s["ratios"],
        "max_dbo10_africa_only": s["max_dbo10_africa_only"],
        "tracts_den_looking_ge34.15": tract_clusters(v["reps"], True, den_key),
        "tracts_all_types_ge34.15": tract_clusters(v["reps"], False, "tract_any") if den_key == "tract" and any("tract_any" in x.get("M", {}) for r in v["reps"] for x in r["windows"]) else None,
    }

runs = {}
runs["tuned_fullgc_100bp"] = score(RES + "rescore_pyrho_yri_gcfull100_path1tuned_120.json", "tract")
import os
if os.path.exists(RES + "rescore_pyrho_yri_gcfull300_path1tuned_120.json"):
    runs["tuned_fullgc_300bp"] = score(RES + "rescore_pyrho_yri_gcfull300_path1tuned_120.json", "tract")
# original 5% Path 1 full GC, for reference (den tracts only; no tract_any stored)
runs["original_5pct_127ka_fullgc_100bp"] = score(RES + "rescore_pyrho_yri_gcfull_path1_120.json", "tract")

prev = json.load(open(OUT + "path1_vs_path2_summary.json"))
out = {
    "note": "UNTESTED HYPOTHESIS WORK. Tuned Path 1: ghost split 2.75 Ma, 1.5% pulse into Africans at 250 ka, 5% pulse into Denisovans at 350 ka, full gene conversion 5.9e-8. Same followup6 pipeline (pyrho_yri, strict+archaic mask, simrule, catalog metric, 120 stratified 5-Mb reps, seeds 9000+41*i). Counts per genome (2.8 Gb, stratum-reweighted).",
    "real_1000G_AFR": {"ultra_deep_den_looking": 12, "ultra_deep_den_looking_f1015": 8, "ultra_deep_all_verified": 93,
                       "ultra_deep_all_dense_baseline": 530.7, "median_unbroken_length_kb_34": 59.8, "median_length_age_yr_34": 127000,
                       "deep_neither_over_both": 8.93},
    "tuned_runs": runs,
    "path2_full_gc": {k: prev["path2_african_stem_followup6"][k] for k in ("ragsdale_gcfull", "cousins_gcfull")},
}
json.dump(out, open(OUT + "tuned_path1_summary.json", "w"), indent=1)
for k, r in runs.items():
    e = r["per_genome"]; se = r["per_genome_se"]; t = r["tracts_den_looking_ge34.15"]; ta = r["tracts_all_types_ge34.15"]
    print("%s n=%d | ge_den %.2f+-%.2f | f1015 %.2f+-%.2f | ge_all %.1f+-%.1f | deep nei/both %s | deep D/N/nei/both %.1f/%.1f/%.1f/%.1f | den tract med %s kb age %s n=%s | alltype tract med %s n=%s" % (
        k, r["n_reps"], e["ge_den"], se["ge_den"], e["ge_den_f1015"], se["ge_den_f1015"], e["ge_all"], se["ge_all"],
        r["ratios"]["deep_neither_over_both"], e["deep_den"], e["deep_nea"], e["deep_neither"], e["deep_both"],
        t.get("length_kb_median"), t.get("length_age_yr_median"), t.get("n_clusters"),
        ta.get("length_kb_median") if ta else None, ta.get("n_clusters") if ta else None))
