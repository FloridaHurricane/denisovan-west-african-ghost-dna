#!/usr/bin/env python3
"""GD-58 Check A/B: compare real dense baseline to 600-rep followup5 rescores; effect of a global downward
dbo10 scaling (effective mutation rate / callable density) on sim deep_all and ge_all; block-rule effect. UNTESTED HYPOTHESIS WORK."""
import json, glob, os, sys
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
def strict_ok(rep):
    W = np.array([x["w"] for x in rep["windows"]], dtype=np.int64)
    if not len(W): return {}
    A = rep["start"] + W * 17000
    sc = CUM[rep["chr"]](A + 34000) - CUM[rep["chr"]](A)
    return {int(w): bool(c >= 12000) for w, c in zip(W, sc)}
def prep(rep, mode, rule, scale=1.0):
    ok = strict_ok(rep) if mode == "M" else {}
    ws = []
    for x in rep["windows"]:
        if mode not in x: continue
        if mode == "M" and not ok.get(x["w"], False): continue
        y = x[mode]
        if rule == "sim" and not y["simrule"]: continue
        d = y["dbo10"] * scale
        ws.append({"w": x["w"], "rate": x.get("rate"), mode: dict(y, dbo10=d, deep=bool(d >= 20), type=y["type_cat"])})
    return dict(rep, windows=ws)
QS = [50, 75, 90, 95, 99, 99.5, 99.9]
def pct(v):
    v = np.asarray(v, float); d = {"n": int(len(v))}
    for q in QS: d["p%g" % q] = round(float(np.percentile(v, q)), 2)
    d["max"] = round(float(v.max()), 2)
    d["frac_ge20"] = round(float((v >= 20).mean()), 4); d["frac_ge34.15"] = round(float((v >= 34.15).mean()), 5)
    return d
base = json.load(open("results/baseline_partial.json"))
real_med = {k: base["real_dense_chr19_22"][k]["p50"] for k in base["real_dense_chr19_22"]}
out = {"simulated": {}}
SCALES = [1.0, 0.95, 0.90, 0.875, 0.85, 0.80]
for fn in sorted(glob.glob(F5 + "results/rescore_*_600.json")):
    D = json.load(open(fn)); tag = os.path.basename(fn)[8:-5]; tag = tag[:tag.rindex("_")]
    for model, v in D.items():
        o = {"n_reps": v["n_reps"]}
        for mode in ("M", "U"):
            for rule in ("sim", "cat"):
                vals = []
                for r in v["reps"]:
                    for y in prep(r, mode, rule)["windows"]: vals.append(y[mode]["dbo10"])
                key = "%s|blockrule_%s" % (mode, rule)
                oo = {"dbo10": pct(vals)}
                for sc in SCALES:
                    rr = [prep(r, mode, rule, sc) for r in v["reps"]]
                    e = s5.summarize(rr, mode)["per_genome_2.8Gb_reweighted"]
                    oo["scale_%g" % sc] = {"deep_all": e["deep_all"], "ge_all": e["ge_all"], "ge_den": e["ge_den"]}
                # scale that matches real median
                rk = "%s|%s|all" % (mode, "simrule" if rule == "sim" else "catrule")
                oo["median_ratio_sim_over_real"] = round(oo["dbo10"]["p50"] / real_med[rk], 4)
                oo["scale_to_match_real_median"] = round(real_med[rk] / oo["dbo10"]["p50"], 4)
                # apply median-matching scale
                rr = [prep(r, mode, rule, oo["scale_to_match_real_median"]) for r in v["reps"]]
                e = s5.summarize(rr, mode)["per_genome_2.8Gb_reweighted"]
                oo["median_matched"] = {"deep_all": e["deep_all"], "ge_all": e["ge_all"], "ge_den": e["ge_den"]}
                # quantile matching: scale chosen so sim p50..p90 match? skip
                o[key] = oo
        out["simulated"][tag] = o
        m = o["M|blockrule_sim"]
        print(tag, "M|sim p50", m["dbo10"]["p50"], "ratio", m["median_ratio_sim_over_real"], "deep_all", {k: m[k]["deep_all"] for k in m if k.startswith("scale_") and isinstance(m[k], dict)}, "matched", m["median_matched"], flush=True)
json.dump(out, open("results/audit_scaling.json", "w"), indent=1)
