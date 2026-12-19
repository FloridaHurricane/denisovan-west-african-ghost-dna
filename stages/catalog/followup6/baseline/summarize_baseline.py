#!/usr/bin/env python3
"""GD-58: summarize dense real 1000G AFR 34-kb dbo10 baseline (chr19-22, 17-kb step) and audit the
real-vs-sim deep_all gap. UNTESTED HYPOTHESIS WORK."""
import json, glob, os, sys, collections
import numpy as np
B = "/workspace/ghost-dna/catalog/followup6/baseline/"; RES = B + "results/"
F5 = "/workspace/ghost-dna/catalog/followup5/results/"
HGLEN = {"1":249250621,"2":243199373,"3":198022430,"4":191154276,"5":180915260,"6":171115067,"7":159138663,"8":146364022,
 "9":141213431,"10":135534747,"11":135006516,"12":133851895,"13":115169878,"14":107349540,"15":102531392,"16":90354753,
 "17":81195210,"18":78077248,"19":59128983,"20":63025520,"21":48129895,"22":51304566}
QS = [50, 75, 90, 95, 99, 99.5, 99.9]
def pct(v):
    v = np.asarray(v, float); d = {"n": int(len(v))}
    if len(v) == 0: return d
    for q in QS: d["p%g" % q] = round(float(np.percentile(v, q)), 2)
    d["max"] = round(float(v.max()), 2); d["mean"] = round(float(v.mean()), 2)
    d["frac_ge20"] = round(float((v >= 20).mean()), 4); d["frac_ge34.15"] = round(float((v >= 34.15).mean()), 5)
    return d
def clusters(ws):
    n = 0; prev = None
    for w in sorted(ws):
        if prev is None or w - prev > 2: n += 1
        prev = w
    return n

W = []
chroms = []
for fn in sorted(glob.glob(RES + "dense_real_chr*.json")):
    d = json.load(open(fn)); chroms.append(d["chr"]); W += d["windows"]
for x in W: x["wi"] = x["start"] // 17000
LEN = sum(HGLEN[c] for c in chroms)
out = {"note": "UNTESTED HYPOTHESIS WORK", "chroms": chroms, "bp_scanned": LEN, "n_grid_windows_17kb_step": len(W)}

def real_select(mode, rule, strict=True):
    """returns counted list of (chr, wi, dbo10, f_ooa, rec) and not_counted counter; mirrors followup5/dbo_distribution.py"""
    vals = []; nc = collections.Counter(); ncons = 0
    for x in W:
        if mode == "M" and strict and x["strict_call"] < 12000: continue
        ncons += 1
        y = x[mode]
        if "dbo10" not in y:
            nc[y.get("skip", "nb0")] += 1; continue
        if not y[rule]: nc["block_rule"] += 1; continue
        vals.append((x["chr"], x["wi"], y["dbo10"], y["f_ooa"], x))
    return vals, nc, ncons

real = {}
for mode in ("U", "M"):
    for rule in ("simrule", "catrule"):
        for ao in (False, True):
            vals, nc, ncons = real_select(mode, rule)
            v = [t[2] for t in vals if (not ao or t[3] <= 0.015)]
            d = pct(v); d["windows_considered"] = ncons; d["not_counted"] = dict(nc)
            d["frac_of_all_grid_windows_counted"] = round(len(v) / len(W), 4)
            d["n_ge20"] = int(sum(1 for z in v if z >= 20)); d["n_ge34.15"] = int(sum(1 for z in v if z >= 34.15))
            d["frac_of_all_grid_windows_ge20"] = round(d["n_ge20"] / len(W), 5)
            d["frac_of_all_grid_windows_ge34.15"] = round(d["n_ge34.15"] / len(W), 5)
            # clusters (same rule as summarize5.clusters: new cluster if window index gap > 2), per chromosome
            for lab, cond in (("ge20", lambda z: z >= 20), ("ge34.15", lambda z: z >= 34.15)):
                c = 0
                for ch in chroms:
                    c += clusters([t[1] for t in vals if t[0] == ch and (not ao or t[3] <= 0.015) and cond(t[2])])
                d["clusters_" + lab] = c
                d["clusters_%s_per_2.8Gb" % lab] = round(c * 2.8e9 / LEN, 1)
            real["%s|%s|%s" % (mode, rule, "africa_only" if ao else "all")] = d
out["real_dense_chr19_22"] = real

# ---------- candidate preselection check: how many dense deep windows would the Tier-1 screen have picked? ----------
cand = {}
vals, nc, ncons = real_select("M", "catrule")
for lab, cond in (("deep_ge20", lambda z: z >= 20), ("ge34.15", lambda z: z >= 34.15)):
    sel = [t for t in vals if t[3] <= 0.015 and cond(t[2])]
    hit = [t for t in sel if t[4]["afr10_ooa0"] >= 50 or t[4]["afr08_ooa0"] >= 65]
    a10 = np.array([t[4]["afr10_ooa0"] for t in sel]) if sel else np.array([0])
    cand[lab] = {"deep_windows": len(sel), "windows_meeting_tier1_candidate_screen(afr10_ooa0>=50 or afr08_ooa0>=65)": len(hit),
                 "fraction_meeting_screen": round(len(hit) / max(1, len(sel)), 4),
                 "afr10_ooa0_percentiles_p10_p50_p90": [float(np.percentile(a10, q)) for q in (10, 50, 90)]}
# also U mode (unmasked private counts closer to the sites-file screen)
valsU, _, _ = real_select("U", "catrule")
for lab, cond in (("deep_ge20", lambda z: z >= 20), ("ge34.15", lambda z: z >= 34.15)):
    sel = [t for t in valsU if t[3] <= 0.015 and cond(t[2])]
    hit = [t for t in sel if t[4]["afr10_ooa0"] >= 50 or t[4]["afr08_ooa0"] >= 65]
    cand["U_" + lab] = {"deep_windows": len(sel), "windows_meeting_tier1_candidate_screen": len(hit),
                       "fraction_meeting_screen": round(len(hit) / max(1, len(sel)), 4)}
out["tier1_candidate_screen_capture"] = cand

# Tier-1 real counts restricted to chr19-22
rows = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier1_eval.jsonl") if l.strip()]
ok = [r for r in rows if not r.get("skip") and r["source"] != "CTRL" and r["win_kb"] == 34 and r["ch"] in chroms]
out["real_tier1_chr19_22"] = {"deep_ge20_africa_only": sum(1 for r in ok if r["f_blk_ooa"] <= 0.015 and r["d_blk_ord"] >= 20),
                             "ge34.15_africa_only": sum(1 for r in ok if r["f_blk_ooa"] <= 0.015 and r["d_blk_ord"] >= 34.15),
                             "tier1_34kb_evaluated_chr19_22": len(ok)}
json.dump(out, open(RES + "baseline_partial.json", "w"), indent=1)
print(json.dumps({k: out[k] for k in ("chroms", "n_grid_windows_17kb_step", "tier1_candidate_screen_capture", "real_tier1_chr19_22")}, indent=1))
for k, d in real.items(): print(k, {kk: d[kk] for kk in d if kk != "not_counted"}, d["not_counted"])
