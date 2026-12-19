#!/usr/bin/env python3
"""GD-62: write denisovan_origin_34.tsv and summary_step1_step2.json. UNTESTED HYPOTHESIS WORK."""
import json, csv, numpy as np, sys
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin")
import analyze_denisovan_origin as M
O = M.O
d = json.load(open(O + "scratch/analysis.json"))
rows = d["rows"]
notes = {}
for nm in M.apc:
    w, H = M.load(nm); g, core = M.groups_core(nm, w, H); notes[nm] = M.GROUP_NOTE[nm]
WEAK = {"34kb_afr10_ge50_chr17_14566000": "weak/unclear: Altai Denisovan is not closer to the African deep copies than to ordinary Africans; only 4 diagnostic sites",
        "34kb_afr10_ge50_chr15_54534000": "weak: Denisovan only slightly closer to deep copies than to ordinary Africans",
        "34kb_afr10_ge50_chr3_143410000": "deep copies only moderately closer to Denisovan than ordinary Africans are",
        "34kb_afr10_ge50_chr11_452000": "deep copies only moderately closer to Denisovan than ordinary Africans are"}
def f(x):
    try: return float(x)
    except: return float("nan")
for r in rows:
    nm = r["id"]
    r["group_note"] = notes[nm]
    r["match_quality_note"] = WEAK.get(nm, "")
    r["is_chr10_blockD"] = nm == "34kb_afr10_ge50_chr10_66426000"
    t = f(r["split_den_apecal_Ma_all"])
    ns, an = r["s1_new_shared"], r["s1_anc_shared"]
    frac = f(r["s1_new_share_frac"])
    # step 1 clue
    if nm in WEAK and nm.endswith("chr17_14566000"):
        c1 = "unclear (weak Denisovan match)"
    elif t < 0.3:
        c1 = "Path 1 clue: tight match (<300 ka)"
    elif ns + an == 0:
        c1 = "unclear"
    elif frac >= 0.5 and t <= 1.2:
        c1 = "Path 1 clue: mostly shared new letters, split 300 ka-1.2 Ma"
    elif frac < 0.45:
        c1 = "Path 2-leaning: shared letters mostly old ape-like"
    elif t > 1.2:
        c1 = "Path 2-leaning: split older than 1.2 Ma"
    else:
        c1 = "mixed"
    r["step1_clue"] = c1
    # step 2 clue
    at, dt = f(r["s2_afr_tract_kb"]), f(r["s2_den_tract_kb"])
    bp = r["s2_breakpoints"]
    if r["s2_den_any_censored"] or (r["s2_den_core_signal"] != "" and f(r["s2_den_core_signal"]) <= 0):
        c2 = "unclear (Denisovan edge not readable)"
    elif bp == "both ends different":
        c2 = "Path 1 clue: ends differ"
    elif max(at, dt) >= 100:
        c2 = "Path 1 clue: long piece"
    elif bp == "both ends similar" and r["s2_shared_end_on_hotspot"] is True:
        c2 = "short piece, same ends, but a cut-here hotspot sits at a shared end (cannot tell)"
    elif bp == "both ends similar":
        c2 = "Path 2-leaning: short piece, same ends, no hotspot"
    else:
        c2 = "short piece, one end similar"
    r["step2_clue"] = c2
cols = ["id", "ch", "hg19_start", "hg38_start", "hg38_end", "is_chr10_blockD", "group_note", "match_quality_note", "n_blk_haps", "n_ord_haps", "f_blk_found",
        "core_bp", "den_callable_frac", "den_status", "den_het_sites_core", "den_gq_median_core",
        "s1_diag", "s1_pol", "s1_new_shared", "s1_new_shared_noncpg", "s1_new_shared_tv", "s1_new_notshared", "s1_anc_shared", "s1_anc_shared_noncpg", "s1_anc_notshared",
        "s1_new_share_frac", "s1_new_share_frac_noncpg",
        "d_blk_den_all_all", "d_blk_den_gq30_all", "d_blk_den_all_tv", "d_blk_den_all_nodmg", "d_blk_den_all_noncpg", "d_blk_ord", "d_ord_den", "within_blk_div_per10kb", "n_sites_all", "n_sites_gq30",
        "ape_rate_ratio", "local_tv_fraction_human_chimp",
        "split_den_uncal_Ma_all", "split_den_apecal_Ma_all", "split_den_apecal_Ma_noncpg", "split_den_apecal_Ma_tv_scaled", "split_den_apecal_Ma_nodmg", "split_blk_ord_apecal_Ma", "catalog_t_blk_den_cal_Ma",
        "bucket_apecal", "bucket_uncal", "bucket_damage_excluded", "bucket_gq30", "step1_clue"]
cols += [k for k in rows[0] if k.startswith("s2_")] + ["step2_clue"]
with open(O + "denisovan_origin_34.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader()
    for r in rows: w.writerow(r)

def cnt(key, rs=rows):
    out = {}
    for r in rs: out[str(r[key])] = out.get(str(r[key]), 0) + 1
    return out
def med(key, rs=rows):
    v = [f(r[key]) for r in rs if f(r[key]) == f(r[key])]
    return round(float(np.median(v)), 3) if v else None
def rng(key, rs=rows):
    v = [f(r[key]) for r in rs if f(r[key]) == f(r[key])]
    return [round(min(v), 3), round(max(v), 3)] if v else None
tot = {k: int(sum(r[k] for r in rows)) for k in ["s1_new_shared", "s1_new_shared_noncpg", "s1_new_shared_tv", "s1_anc_shared", "s1_anc_shared_noncpg", "s1_new_notshared", "s1_anc_notshared"]}
bd = [r for r in rows if r["is_chr10_blockD"]][0]
bdk = {k: bd[k] for k in cols if k in bd and k not in ("group_note",)}
summary = {
 "status": "UNTESTED HYPOTHESIS. GD-62 steps 1 and 2 on the 34 Denisovan-looking African stretches.",
 "n_stretches": len(rows),
 "step1": {
   "totals_across_34": tot,
   "share_of_shared_letters_that_are_new": round(tot["s1_new_shared"] / (tot["s1_new_shared"] + tot["s1_anc_shared"]), 3),
   "share_of_shared_letters_that_are_new_noncpg": round(tot["s1_new_shared_noncpg"] / (tot["s1_new_shared_noncpg"] + tot["s1_anc_shared_noncpg"]), 3),
   "per_stretch_new_share_frac_median": med("s1_new_share_frac"),
   "stretches_with_more_shared_new_than_shared_old": int(sum(1 for r in rows if r["s1_new_shared"] > r["s1_anc_shared"])),
   "stretches_with_more_shared_old_than_shared_new": int(sum(1 for r in rows if r["s1_anc_shared"] > r["s1_new_shared"])),
   "stretches_equal": int(sum(1 for r in rows if r["s1_anc_shared"] == r["s1_new_shared"])),
   "split_apecal_Ma_median": med("split_den_apecal_Ma_all"), "split_apecal_Ma_range": rng("split_den_apecal_Ma_all"),
   "split_uncal_Ma_median": med("split_den_uncal_Ma_all"),
   "buckets_apecal": cnt("bucket_apecal"), "buckets_uncal": cnt("bucket_uncal"),
   "buckets_damage_excluded_CT_GA": cnt("bucket_damage_excluded"), "buckets_gq30": cnt("bucket_gq30"),
   "buckets_noncpg": cnt_nc if (cnt_nc := None) else None,
   "split_tv_scaled_Ma_median": med("split_den_apecal_Ma_tv_scaled"),
   "split_noncpg_Ma_median": med("split_den_apecal_Ma_noncpg"),
   "den_status_counts": cnt("den_status"),
   "step1_clues": cnt("step1_clue"),
 },
 "step2": {
   "afr_tract_kb_median": med("s2_afr_tract_kb"), "afr_tract_kb_range": rng("s2_afr_tract_kb"),
   "den_tract_kb_median": med("s2_den_tract_kb"), "den_tract_kb_range": rng("s2_den_tract_kb"),
   "afr_tract_ge_100kb": int(sum(1 for r in rows if f(r["s2_afr_tract_kb"]) >= 100)),
   "den_tract_ge_100kb": int(sum(1 for r in rows if f(r["s2_den_tract_kb"]) >= 100 and not r["s2_den_any_censored"])),
   "afr_tract_le_50kb": int(sum(1 for r in rows if f(r["s2_afr_tract_kb"]) <= 50)),
   "breakpoints": cnt("s2_breakpoints"),
   "den_edge_censored_or_unreadable": int(sum(1 for r in rows if r["s2_den_any_censored"])),
   "shared_end_on_hotspot_among_both_similar": int(sum(1 for r in rows if r["s2_breakpoints"] == "both ends similar" and r["s2_shared_end_on_hotspot"] is True)),
   "both_similar_count": int(sum(1 for r in rows if r["s2_breakpoints"] == "both ends similar")),
   "step2_clues": cnt("step2_clue"),
   "method_note": "5-kb bins, 3-bin smoothing; African edge = where deep-vs-ordinary copy differences per 10 kb fall below halfway between core and outer-flank background for 2 bins; Denisovan edge = same rule on (Denisovan-to-ordinary minus Denisovan-to-deep) differences. Ends 'similar' if within 15 kb. Hotspot = deCODE 2019 rate max >= 5 cM/Mb within +/-5 kb of the end. The Denisovan edge can only be seen where deep and ordinary African copies differ, so shared ends are partly built in.",
 },
 "chr10_blockD": bdk,
 "group_redefinitions": {nm: notes[nm] for nm in notes if "redef" in notes[nm]},
 "weak_or_unclear": WEAK,
}
nc = {}
for r in rows:
    b = M.bucket(f(r["split_den_apecal_Ma_noncpg"])); nc[b] = nc.get(b, 0) + 1
summary["step1"]["buckets_noncpg"] = nc
tv = {}
for r in rows:
    v = f(r["split_den_apecal_Ma_tv_scaled"])
    if v == v:
        b = M.bucket(v); tv[b] = tv.get(b, 0) + 1
summary["step1"]["buckets_tv_scaled"] = tv
# combined tally
comb = {}
for r in rows:
    a = "Path1" if r["step1_clue"].startswith("Path 1") else ("Path2" if r["step1_clue"].startswith("Path 2") else "other")
    b = "Path1" if r["step2_clue"].startswith("Path 1") else ("Path2" if r["step2_clue"].startswith("Path 2") else "other")
    k = "step1=%s; step2=%s" % (a, b); comb[k] = comb.get(k, 0) + 1
    r["combined"] = k
summary["combined_tally"] = comb
summary["combined_lists"] = {}
for r in rows:
    summary["combined_lists"].setdefault(r["combined"], []).append(r["id"][16:])
json.dump(summary, open(O + "summary_step1_step2.json", "w"), indent=1, default=str)
# rewrite tsv with combined
cols2 = cols + ["combined"]
with open(O + "denisovan_origin_34.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols2, delimiter="\t", extrasaction="ignore"); w.writeheader()
    for r in rows: w.writerow(r)
json.dump(dict(rows=rows, profs=d["profs"]), open(O + "scratch/analysis_labeled.json", "w"), default=str)
print(json.dumps({k: summary[k] for k in ("step1", "step2", "combined_tally", "combined_lists", "group_redefinitions")}, indent=1, default=str))
print(json.dumps(bdk, indent=0, default=str)[:3000])
