"""Scoring helpers copied from path1_gc_showdown/summarize_tuned.py (same strict+archaic mask, simrule, stratum reweighting).
UNTESTED HYPOTHESIS WORK."""
import json, sys
sys.dont_write_bytecode = True
import numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/"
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
def tract_clusters(reps, den_only):
    L_ = []; A_ = []; R_ = []
    for r in reps:
        ok = strict_flags(r); hits = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if not (y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15): continue
            if den_only and y["type_cat"] not in DEN: continue
            key = "tract" if (den_only or "tract" in y) else "tract_any"
            if den_only: key = "tract"
            if key in y: hits.append((x["w"], y[key], y["dbo10"], x.get("rate")))
            elif "tract_any" in y: hits.append((x["w"], y["tract_any"], y["dbo10"], x.get("rate")))
        hits.sort(key=lambda t: t[0])
        if not hits: continue
        cl = [[hits[0]]]
        for h in hits[1:]:
            if h[0] - cl[-1][-1][0] > 2: cl.append([h])
            else: cl[-1].append(h)
        for g in cl:
            b = max(g, key=lambda h: h[2])
            L_.append(b[1]["length_kb"])
            if b[1]["length_age_yr"] is not None: A_.append(b[1]["length_age_yr"])
            if b[3] is not None: R_.append(b[3])
    return np.array(L_), np.array(A_), np.array(R_)
def desc(L_, A_):
    if not len(L_): return {"n_tracts": 0}
    return {"n_tracts": int(len(L_)), "median_kb": round(float(np.median(L_)), 1),
            "iqr_kb": [round(float(np.percentile(L_, 25)), 1), round(float(np.percentile(L_, 75)), 1)],
            "median_length_age_yr": round(float(np.median(A_)), 0) if len(A_) else None,
            "lengths_kb": [round(float(v), 2) for v in L_]}
def raw_counts(reps, den_only):
    n = 0
    for r in reps:
        ok = strict_flags(r); hits = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if not (y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15): continue
            if den_only and y["type_cat"] not in DEN: continue
            hits.append(x["w"])
    return len(hits)
