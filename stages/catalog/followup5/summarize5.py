#!/usr/bin/env python3
"""Summaries for part 6 (real maps, masked/unmasked) with part 5's stratum reweighting. UNTESTED HYPOTHESIS WORK."""
import json, collections, sys, glob, os
import numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/results/"
DES = json.load(open("/workspace/ghost-dna/catalog/followup4/results/design.json"))
sizes = {int(k): v for k, v in DES["stratum_sizes"].items()}; N = sum(sizes.values())
gshare = {k: sizes[k] / N for k in sizes}
DEN = ("Den", "DenLean"); NEA = ("Nea", "NeaLean")
SCALE = 2800.0 / 5.0

def clusters(ws):
    n = 0; prev = None
    for w in sorted(ws):
        if prev is None or w - prev > 2: n += 1
        prev = w
    return n

def rep_counts(rep, mode, typekey="type"):
    W = [(x["w"], x[mode], x.get("rate")) for x in rep["windows"] if mode in x]
    ao = [(w, x, r) for w, x, r in W if x["f_ooa"] <= 0.015]
    deep = [t for t in ao if t[1]["deep"]]
    hits = [t for t in ao if t[1]["dbo10"] >= 34.15]
    T = lambda x: x[typekey] if typekey in x else x["type"]
    c = lambda L_, ts: clusters([w for w, x, r in L_ if T(x) in ts])
    den_hits = [t for t in hits if T(t[1]) in DEN]
    denf = [t for t in den_hits if 0.10 <= t[1]["f_afr"] <= 0.15]
    denf_cold = [t for t in denf if r_ok(t[2]) and t[2] <= 0.05]
    return {
        "deep_den": c(deep, DEN), "deep_nea": c(deep, NEA), "deep_neither": c(deep, ("Neither",)), "deep_both": c(deep, ("Both",)),
        "deep_all": clusters([w for w, x, r in deep]),
        "ge_all": clusters([w for w, x, r in hits]),
        "ge_den": c(hits, DEN), "ge_nea": c(hits, NEA), "ge_neither": c(hits, ("Neither",)), "ge_both": c(hits, ("Both",)),
        "ge_den_f1015": clusters([w for w, x, r in denf]),
        "ge_den_f1015_cold": clusters([w for w, x, r in denf_cold]),
        "max_ao": max([x["dbo10"] for w, x, r in ao] or [0]),
        "max_ao_den_deep": max([x["dbo10"] for w, x, r in deep if T(x) in DEN] or [0]),
        "n_ge_windows": len(hits), "n_den_ge_windows": len(den_hits), "n_den_ge_f_windows": len(denf),
        "windows": len(W),
    }
def r_ok(r): return r is not None and not (isinstance(r, float) and np.isnan(r))

def summarize(reps, mode, typekey="type"):
    rc = [(r["stratum"], rep_counts(r, mode, typekey)) for r in reps]
    keys = [k for k in rc[0][1] if not k.startswith("max")]
    est = {}; se = {}
    for k in keys:
        tot = 0.0; var = 0.0
        for st in sizes:
            vals = np.array([c[k] for s, c in rc if s == st], float)
            if len(vals) == 0: continue
            tot += gshare[st] * vals.mean()
            if len(vals) > 1: var += gshare[st] ** 2 * vals.var(ddof=1) / len(vals)
        est[k] = round(tot * SCALE, 2); se[k] = round(np.sqrt(var) * SCALE, 2)
    dd = est["deep_den"] + est["deep_nea"] + est["deep_neither"] + est["deep_both"]
    ratios = {
        "deep_Den:Nea:neither:both": [round(est[k] / est["deep_den"], 2) if est["deep_den"] else None for k in ["deep_den", "deep_nea", "deep_neither", "deep_both"]],
        "deep_neither_over_both": round(est["deep_neither"] / est["deep_both"], 3) if est["deep_both"] else None,
        "fraction_deep_reaching_ge34.15": round(est["ge_all"] / dd, 4) if dd else None,
        "ge_Den:Nea:neither:both": [round(est[k] / est["ge_den"], 2) if est["ge_den"] else None for k in ["ge_den", "ge_nea", "ge_neither", "ge_both"]],
    }
    return {"n_reps": len(reps), "Mb_simulated": len(reps) * 5,
            "reps_by_stratum": dict(collections.Counter(s for s, _ in rc)),
            "max_dbo10_africa_only": round(max(c["max_ao"] for _, c in rc), 2),
            "max_dbo10_africa_only_den_type_deep": round(max(c["max_ao_den_deep"] for _, c in rc), 2),
            "africa_only_ge34.15_windows": int(sum(c["n_ge_windows"] for _, c in rc)),
            "africa_only_den_type_ge34.15_windows": int(sum(c["n_den_ge_windows"] for _, c in rc)),
            "africa_only_den_type_ge34.15_freq10to15_windows": int(sum(c["n_den_ge_f_windows"] for _, c in rc)),
            "per_genome_2.8Gb_reweighted": est, "per_genome_se": se, "ratios": ratios}

out = {}
for fn in sorted(glob.glob(F5 + "sim_followup5_*.json")):
    tag = os.path.basename(fn)[len("sim_followup5_"):-5]
    D = json.load(open(fn))
    for model, v in D.items():
        out[tag + "|" + model] = {"U_unmasked": summarize(v["reps"], "U"),
                                  "U_unmasked_catalog_scale_types": summarize(v["reps"], "U", "type10k"),
                                  "M_masked_archaic_callable": summarize(v["reps"], "M")}
json.dump({"note": "UNTESTED HYPOTHESIS WORK", "runs": out}, open(F5 + "summary5.json", "w"), indent=1)
for k, o in out.items():
    for var in ["U_unmasked", "U_unmasked_catalog_scale_types", "M_masked_archaic_callable"]:
        s = o[var]; e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]; rr = s["ratios"]
        print(k, var, "reps", s["n_reps"], "maxAO", s["max_dbo10_africa_only"], "maxDen", s["max_dbo10_africa_only_den_type_deep"], "geW", s["africa_only_ge34.15_windows"], "denW", s["africa_only_den_type_ge34.15_windows"], "denFW", s["africa_only_den_type_ge34.15_freq10to15_windows"])
        print("    deep D/N/neither/both %.1f+-%.1f / %.1f+-%.1f / %.1f+-%.1f / %.1f | neither/both %s | frac deep>=34.15 %s" % (e["deep_den"], se["deep_den"], e["deep_nea"], se["deep_nea"], e["deep_neither"], se["deep_neither"], e["deep_both"], rr["deep_neither_over_both"], rr["fraction_deep_reaching_ge34.15"]))
        print("    ge34 all %.1f | D/N/neither/both %.1f+-%.1f / %.1f / %.1f+-%.1f / %.1f | denF %.2f+-%.2f | denF cold %.2f+-%.2f" % (e["ge_all"], e["ge_den"], se["ge_den"], e["ge_nea"], e["ge_neither"], se["ge_neither"], e["ge_both"], e["ge_den_f1015"], se["ge_den_f1015"], e["ge_den_f1015_cold"], se["ge_den_f1015_cold"]))
