#!/usr/bin/env python3
"""Check 1b: recheck coldspot enrichment of deep catalog stretches on the deCODE pedigree-based map
(Kong et al. 2010 sex-averaged, lifted to GRCh38 by stdpopsim), independent of the LD-based HapMap II map.
UNTESTED HYPOTHESIS WORK."""
import json, numpy as np
FU = "/workspace/ghost-dna/catalog/followup/"; SC = FU + "scratch/"
maps = {}
for ch in map(str, range(1, 23)):
    a = np.loadtxt(SC + f"genetic_map_Hg38_chr{ch}.txt", skiprows=1, usecols=(1, 2))
    maps[ch] = (a[:, 0].astype(np.int64), a[:, 1])
def rate(ch, b, e):
    p, r = maps[ch]; m = (p >= b) & (p <= e)
    return float(r[m].mean()) if m.sum() else np.nan
# genome background: all 34-kb windows (10-kb step) covered by the map
bg = []
for ch in maps:
    p = maps[ch][0]
    for s in range(int(p[0]), int(p[-1]) - 34000, 10000):
        v = rate(ch, s, s + 34000)
        if not np.isnan(v): bg.append(v)
bg = np.array(bg)
t2 = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier2_verified.jsonl")]
ARCH = ("Verified-Denisovan-derived", "Verified-Neanderthal-derived", "Verified-Both-archaic",
        "Denisovan-closer-ancestral/mixed", "Neanderthal-closer-ancestral/mixed")
clean = [r for r in t2 if r["source"] != "CTRL" and not r["segdup"] and r["t_blk_ord_cal_Ma"] >= 1.8 and r["verdict"] in ARCH]
deep4 = [r for r in clean if r["t_blk_ord_cal_Ma"] >= 4.0]
ghost = [r for r in t2 if r["verdict"] == "Verified-Deep-Ghost"]
def summ(rs, name):
    d = np.array([rate(r["ch"], r["b38"], r["e38"]) for r in rs]); d = d[~np.isnan(d)]
    h = np.array([r["recomb_cM_Mb"] for r in rs], float)
    pct = [float((bg < v).mean()) for v in d]
    out = {"name": name, "n": int(len(d)), "decode_median": round(float(np.median(d)), 3),
           "decode_median_genome_percentile": round(float(np.median(pct)), 3),
           "decode_n_below_genome_median": int((d < np.median(bg)).sum()),
           "hapmap_ucsc_median": round(float(np.median(h[h > 0])), 3) if (h > 0).any() else None,
           "spearman_decode_vs_hapmap": None}
    if len(d) > 3:
        from scipy.stats import spearmanr
        hh = np.array([r["recomb_cM_Mb"] for r in rs], float); dd = np.array([rate(r["ch"], r["b38"], r["e38"]) for r in rs])
        ok = (hh > 0) & ~np.isnan(dd)
        out["spearman_decode_vs_hapmap"] = round(float(spearmanr(dd[ok], hh[ok])[0]), 3)
    return out, d
res = {"genome_background_windows": int(len(bg)), "genome_decode_median": round(float(np.median(bg)), 3),
       "genome_decode_mean": round(float(bg.mean()), 3)}
rows = []
for rs, nm in [(clean, "all clean archaic-closer >=1.8 Ma"), (deep4, "deepest archaic-closer >=4 Ma"),
               ([r for r in clean if r["verdict"] == "Verified-Denisovan-derived"], "verified Denisovan-only"), (ghost, "verified deep neither/ghost + MUC7")]:
    s, d = summ(rs, nm); res[nm] = s
per = []
for r in sorted(deep4, key=lambda r: -r["t_blk_ord_cal_Ma"]):
    v = rate(r["ch"], r["b38"], r["e38"])
    per.append({"id": r["id"], "verdict": r["verdict"], "age": r["t_blk_ord_cal_Ma"], "decode": round(v, 3),
                "decode_pct": round(float((bg < v).mean()), 3), "hapmap_ucsc": r["recomb_cM_Mb"]})
res["deep4_per_locus"] = per
json.dump(res, open(FU + "results/check1b_decode_map.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "deep4_per_locus"}, indent=1))
for p in per: print(p)
