#!/usr/bin/env python3
"""GD-56 final: all 600-rep catalog-metric re-scores -> results/summary5_final_rescore.json.
Summarize catalog-metric re-scores (rescore_catalogmetric.py) with the part 6 stratum reweighting,
archaic mask (M) + 1000G strict mask, old vs catalog type metric, and the simulation vs catalog block-size rule.
Also reports the catalog's Tier-1-style (pre-verification) real counts for a like-for-like comparison.
UNTESTED HYPOTHESIS WORK."""
import json, glob, os, sys, collections
import numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/"
src = open(F5 + "summarize5.py").read(); s5 = type(sys)("s5"); exec(src[:src.index("out = {}")], s5.__dict__)
S = np.load(F5 + "maps/strict_mask_hg38_intervals.npz")
def cumfun(ch):
    iv = S[ch]; s = iv[:, 0].astype(np.int64); e = iv[:, 1].astype(np.int64)
    cs = np.concatenate([[0], np.cumsum(e - s)])
    def cum(x):
        i = np.searchsorted(s, x, side="right")
        out = cs[i].copy(); j = i - 1; m = j >= 0
        out[m] -= np.maximum(0, e[j[m]] - x[m])
        return out
    return cum
CUM = {ch: cumfun(ch) for ch in S.files}

def strict_ok(rep):
    W = np.array([x["w"] for x in rep["windows"]], dtype=np.int64)
    if not len(W): return {}
    A = rep["start"] + W * 17000
    sc = CUM[rep["chr"]](A + 34000) - CUM[rep["chr"]](A)
    return {int(w): bool(c >= 12000) for w, c in zip(W, sc)}

def prep(rep, mode, typekey, rule):
    ok = strict_ok(rep) if mode == "M" else {}
    ws = []
    for x in rep["windows"]:
        if mode not in x: continue
        if mode == "M" and not ok.get(x["w"], False): continue
        y = x[mode]
        if rule == "sim" and not y["simrule"]: continue
        z = {"w": x["w"], "rate": x.get("rate"), mode: dict(y, type=y[typekey])}
        ws.append(z)
    return dict(rep, windows=ws)

out = {}
for fn in sorted(glob.glob(F5 + "results/rescore_*_600.json")):
    D = json.load(open(fn))
    for model, v in D.items():
        tag = os.path.basename(fn)[len("rescore_"):-5]
        tag = tag[len(MAPTAG):].lstrip("_") if False else tag[:-len("_%d" % v["n_reps"])]
        key = tag
        o = {"n_reps": v["n_reps"], "gc": v.get("gc")}
        for mode, mname in (("M", "masked_archaic_plus_strict"), ("U", "unmasked")):
            for rule in ("sim", "cat"):
                for tk, tn in (("type_old", "old_sim_metric"), ("type_cat", "catalog_metric")):
                    reps = [prep(r, mode, tk, rule) for r in v["reps"]]
                    o["%s|blockrule_%s|%s" % (mname, rule, tn)] = s5.summarize(reps, mode)
        out[key] = o

# real catalog, Tier-1 style (before Tier-2 verification), same 34-kb windows, same block rule 5-30%
rows = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier1_eval.jsonl") if l.strip()]
ok = [r for r in rows if not r.get("skip") and r["source"] != "CTRL" and r["win_kb"] == 34]
def grp(t):
    return {"Denisovan-specific": "den", "Denisovan-leaning": "den", "Neanderthal-specific": "nea", "Neanderthal-leaning": "nea",
            "Both-archaic": "both", "Neither/Ghost": "neither"}[t]
real_t1 = {}
for lab, cond in (("deep_ge20", lambda r: r["d_blk_ord"] >= 20), ("ge34.15", lambda r: r["d_blk_ord"] >= 34.15)):
    sel = [r for r in ok if r["f_blk_ooa"] <= 0.015 and cond(r)]
    c = collections.Counter(grp(r["arch_type"]) for r in sel)
    real_t1[lab] = dict(c, total=len(sel))
    real_t1[lab]["den_strict_specific_only"] = sum(1 for r in sel if r["arch_type"] == "Denisovan-specific")
sel = [r for r in ok if r["f_blk_ooa"] <= 0.015 and r["d_blk_ord"] >= 34.15 and grp(r["arch_type"]) == "den" and 0.10 <= r["f_blk_afr"] <= 0.15]
real_t1["ge34.15"]["den_f1015"] = len(sel)
json.dump({"note": "UNTESTED HYPOTHESIS WORK", "real_tier1_style_34kb": real_t1, "runs": out},
          open(F5 + "results/summary5_final_rescore.json", "w"), indent=1)
print("real tier1-style 34kb:", json.dumps(real_t1))
for k, o in out.items():
    print("==", k, "reps", o["n_reps"], "gc", o["gc"])
    for var in o:
        if not isinstance(o[var], dict): continue
        s = o[var]; e = s["per_genome_2.8Gb_reweighted"]; rr = s["ratios"]
        print("  %-62s maxAO %.1f maxDen %.1f | deep D/N/nei/both %.1f/%.1f/%.1f/%.1f all %.1f n/b %s | ge34 all %.1f D/N/nei/both %.1f/%.1f/%.1f/%.1f denF %.2f" % (
            var, s["max_dbo10_africa_only"], s["max_dbo10_africa_only_den_type_deep"],
            e["deep_den"], e["deep_nea"], e["deep_neither"], e["deep_both"], e["deep_all"], rr["deep_neither_over_both"],
            e["ge_all"], e["ge_den"], e["ge_nea"], e["ge_neither"], e["ge_both"], e["ge_den_f1015"]))
