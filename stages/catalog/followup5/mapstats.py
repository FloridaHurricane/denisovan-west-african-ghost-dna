#!/usr/bin/env python3
"""Part 6: quiet-genome fraction (34-kb windows with mean rate <= 0.05 cM/Mb) and block D local rate under
deCODE 2010, deCODE 2019 and pyrho YRI maps, all on GRCh38. UNTESTED HYPOTHESIS WORK."""
import json, numpy as np, pyBigWig
F5 = "/workspace/ghost-dna/catalog/followup5/"; F4 = "/workspace/ghost-dna/catalog/followup4/"
WIN = 34000
BD = (64664651, 64698911)  # block D hg38 chr10

def load(mapname, ch):
    """returns breakpoints starts, ends, rate cM/Mb"""
    if mapname == "decode2010":
        a = np.loadtxt(F4 + f"maps/genetic_map_Hg38_chr{ch}.txt", skiprows=1, usecols=(1, 2))
        p = a[:, 0].astype(np.int64); r = a[:, 1]
        return p[:-1], p[1:], r[:-1]
    if mapname == "decode2019":
        b = pyBigWig.open(F5 + "maps/decode2019_recombAvg_hg38.bw")
        iv = b.intervals("chr" + ch)
        s = np.array([x[0] for x in iv]); e = np.array([x[1] for x in iv]); r = np.array([x[2] for x in iv])
        return s, e, r
    if mapname == "pyrho_yri":
        a = np.loadtxt(F5 + f"maps/hg38/YRI/YRI_recombination_map_hg38_chr_{ch}.bed", skiprows=1, usecols=(1, 2, 3))
        return a[:, 0].astype(np.int64), a[:, 1].astype(np.int64), a[:, 2] * 1e8

def win_rate(s, e, r, a, b):
    """length-weighted mean rate over [a,b); NaN if < 50% covered"""
    i = max(0, np.searchsorted(e, a, side="right") - 1)
    tot = 0.0; cov = 0
    while i < len(s) and s[i] < b:
        lo = max(a, s[i]); hi = min(b, e[i])
        if hi > lo: tot += r[i] * (hi - lo); cov += hi - lo
        i += 1
    return tot / cov if cov >= 0.5 * (b - a) else np.nan

res = {}
for mn in ["decode2010", "decode2019", "pyrho_yri"]:
    rates = []; bd = None; tot_cm = 0
    for ch in map(str, range(1, 23)):
        s, e, r = load(mn, ch)
        tot_cm += float(np.sum(r * (e - s))) / 1e6
        for a in range(int(s[0]), int(e[-1]) - WIN, 10000):
            rates.append(win_rate(s, e, r, a, a + WIN))
        if ch == "10":
            bd = win_rate(s, e, r, *BD)
            bdi = [win_rate(s, e, r, a, a + WIN) for a in range(BD[0] - WIN + 1000, BD[1], 1000)]
    ra = np.array(rates); ok = ~np.isnan(ra)
    res[mn] = {"windows_34kb_step10kb": int(ok.sum()),
               "fraction_le_0.05": round(float((ra[ok] <= 0.05).mean()), 4),
               "fraction_le_0.1": round(float((ra[ok] <= 0.1).mean()), 4),
               "fraction_le_0.2": round(float((ra[ok] <= 0.2).mean()), 4),
               "median_rate": round(float(np.median(ra[ok])), 3),
               "total_genetic_length_cM_autosomes": round(tot_cm, 1),
               "blockD_rate_cM_Mb": round(float(bd), 4),
               "blockD_rate_genome_percentile": round(float((ra[ok] < bd).mean()), 4),
               "blockD_34kb_windows_overlapping_max": round(float(np.nanmax(bdi)), 4)}
    print(mn, res[mn], flush=True)
json.dump({"note": "UNTESTED HYPOTHESIS WORK. Rates in cM/Mb. block D = hg38 chr10:64,664,651-64,698,911.", "maps": res},
          open(F5 + "results_mapstats.json", "w"), indent=1)
