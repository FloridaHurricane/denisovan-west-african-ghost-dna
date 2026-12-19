#!/usr/bin/env python3
"""Neon diagnostic: genome-wide 34-kb divergence (dbo10) distribution, simulated models vs real 1000G AFR random windows.
Window-level (overlapping 17-kb step in sims; independent random windows in real). UNTESTED HYPOTHESIS WORK."""
import json, glob, os, numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/results/"
Q = [50, 90, 95, 99]
def stats(v, n_total_windows=None):
    v = np.asarray(v, float)
    if len(v) == 0: return None
    d = {"n": int(len(v))}
    for q in Q: d["p%d" % q] = round(float(np.percentile(v, q)), 2)
    d["max"] = round(float(v.max()), 2)
    d["frac_ge20"] = round(float((v >= 20).mean()), 4)
    d["frac_ge34.15"] = round(float((v >= 34.15).mean()), 5)
    return d
out = {"note": "UNTESTED HYPOTHESIS WORK"}
# real
R = json.load(open(F5 + "real_random_windows_dbo.json"))["windows"]
real = {}
for mode in ("U", "M"):
    for rule in ("simrule", "catrule"):
        for ao in (False, True):
            vals = []; n_eval = 0; skips = {}
            for w in R:
                if mode == "M" and w["strict_call"] < 12000: continue
                n_eval += 1
                x = w[mode]
                if "dbo10" not in x or x["dbo10"] is None or not np.isfinite(x["dbo10"]):
                    k = x.get("skip", "nb0"); skips[k] = skips.get(k, 0) + 1; continue
                if not x[rule]: skips["block_rule"] = skips.get("block_rule", 0) + 1; continue
                if ao and x["f_ooa"] > 0.015: continue
                vals.append(x["dbo10"])
            key = "%s|%s|%s" % (mode, rule, "africa_only" if ao else "all")
            real[key] = dict(stats(vals) or {}, windows_considered=n_eval, not_counted=skips)
out["real_1000G_random_34kb"] = real
sims = {}
for fn in sorted(glob.glob(F5 + "rescore_*.json")):
    try: D = json.load(open(fn))
    except json.JSONDecodeError: print("skip incomplete", fn); continue
    tag = os.path.basename(fn)[8:-5]; tag = tag[:tag.rindex("_")]
    for model, v in D.items():
        for mode in ("U", "M"):
            for rule in ("simrule", "catrule"):
                for ao in (False, True):
                    vals = []
                    for r in v["reps"]:
                        for x in r["windows"]:
                            if mode not in x: continue
                            y = x[mode]
                            if rule == "simrule" and not y["simrule"]: continue
                            if ao and y["f_ooa"] > 0.015: continue
                            vals.append(y["dbo10"])
                    sims.setdefault(tag + "|" + model, {})["%s|%s|%s" % (mode, rule, "africa_only" if ao else "all")] = stats(vals)
out["simulated"] = sims
json.dump(out, open(F5 + "dbo_distribution_real_vs_sim.json", "w"), indent=1)
def row(name, d):
    if d is None: print(name, "none"); return
    print("%-78s n=%6d  p50 %6.2f p90 %6.2f p95 %6.2f p99 %6.2f max %6.2f  >=20 %.4f  >=34.15 %.5f" % (name, d["n"], d["p50"], d["p90"], d["p95"], d["p99"], d["max"], d["frac_ge20"], d["frac_ge34.15"]))
print("REAL")
for k, d in real.items(): row(k, d); 
for k, d in real.items(): print("   ", k, "considered", d["windows_considered"], d["not_counted"])
for k, dd in sims.items():
    print("SIM", k)
    for kk, d in dd.items(): row("   " + kk, d)
