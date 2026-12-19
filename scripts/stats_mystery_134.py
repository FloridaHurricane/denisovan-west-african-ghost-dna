#!/usr/bin/env python3
"""GD-78: statistics comparing the 134 verified 'neither' (mystery) stretches with the 34 Denisovan-looking stretches:
unbroken lengths, genetic lengths, length-based mixing ages, depth, geography, non-African and hunter-gatherer sharing.
UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
from scipy import stats
O = "/workspace/ghost-dna/catalog/mystery_134/"; CAT = "/workspace/ghost-dna/catalog/"
m = list(csv.DictReader(open(O + "scratch/lengths_geo_134.tsv"), delimiter="\t"))
d = list(csv.DictReader(open(CAT + "traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t"))
g34 = {r["id"]: r for r in csv.DictReader(open(O + "scratch/geo_34_recomputed.tsv"), delimiter="\t")}
T2 = {}
for f in (CAT + "results/tier2_verified.jsonl",):
    for l in open(f):
        x = json.loads(l); T2[x["id"]] = x
def fl(x):
    try: return float(x)
    except: return np.nan
def col(rows, k): return np.array([fl(r.get(k, "")) for r in rows])

# ---- overlap clusters among the 134 (catalog windows that are pieces of one long tract)
m.sort(key=lambda r: (int(r["chrom"][3:]), int(r["tract_start_hg38"])))
cluster = []; cid = -1; cur_end = -1; cur_ch = None
for r in m:
    ch = r["chrom"]; s = int(r["tract_start_hg38"]); e = int(r["tract_end_hg38"])
    if ch == cur_ch and s <= cur_end:
        cur_end = max(cur_end, e)
    else:
        cid += 1; cur_ch = ch; cur_end = e
    cluster.append(cid)
for r, c in zip(m, cluster): r["tract_overlap_cluster"] = c
from collections import Counter, defaultdict
cc = Counter(cluster)
for r in m: r["n_catalog_entries_in_overlap_cluster"] = cc[r["tract_overlap_cluster"]]
# representative = entry with most markers in tract
rep = {}
for r in m:
    c = r["tract_overlap_cluster"]
    if c not in rep or int(r["n_markers_in_tract"]) > int(rep[c]["n_markers_in_tract"]): rep[c] = r
mrep = [r for r in m if rep[r["tract_overlap_cluster"]] is r]
for r in m: r["overlap_cluster_representative"] = rep[r["tract_overlap_cluster"]] is r
clusters_multi = defaultdict(list)
for r in m:
    if cc[r["tract_overlap_cluster"]] > 1: clusters_multi[r["tract_overlap_cluster"]].append(r["id"])

def desc(v):
    v = v[np.isfinite(v)]
    return dict(n=int(len(v)), min=round(float(v.min()), 4), q25=round(float(np.quantile(v, .25)), 4), median=round(float(np.median(v)), 4),
                q75=round(float(np.quantile(v, .75)), 4), max=round(float(v.max()), 4))
def cmp(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    ks, pk = stats.ks_2samp(a, b)
    # rank-biserial effect size: >0 means first group (134) tends larger
    rb = 2.0 * u / (len(a) * len(b)) - 1.0
    return dict(n_mystery=int(len(a)), n_denisovan_looking=int(len(b)), median_mystery=round(float(np.median(a)), 4),
                median_denisovan_looking=round(float(np.median(b)), 4), mannwhitney_U=float(u), mannwhitney_p=round(float(p), 4),
                ks_D=round(float(ks), 4), ks_p=round(float(pk), 4), rank_biserial_mystery_vs_den=round(float(rb), 3))

def gmm1d(x, k, iters=500):
    x = np.asarray(x, float); n = len(x); best = None; rng = np.random.default_rng(1)
    for init in range(5):
        if k == 1: mu = np.array([x.mean()]); sd = np.array([x.std() + 1e-6]); w = np.array([1.0])
        else:
            qs = np.quantile(x, np.linspace(0.1, 0.9, k)) + (rng.normal(0, 0.05, k) if init else 0)
            mu = qs; sd = np.full(k, x.std() + 1e-6); w = np.full(k, 1.0 / k)
        ll_old = -np.inf
        for _ in range(iters):
            lp = np.log(w + 1e-300)[None, :] + stats.norm.logpdf(x[:, None], mu[None, :], sd[None, :])
            mx = lp.max(1); lse = mx + np.log(np.exp(lp - mx[:, None]).sum(1)); ll = lse.sum()
            gam = np.exp(lp - lse[:, None]); Nk = gam.sum(0) + 1e-12
            w = Nk / n; mu = (gam * x[:, None]).sum(0) / Nk
            sd = np.sqrt((gam * (x[:, None] - mu[None, :]) ** 2).sum(0) / Nk + 1e-6)
            if abs(ll - ll_old) < 1e-9: break
            ll_old = ll
        if best is None or ll > best[0]: best = (ll, w.copy(), mu.copy(), sd.copy())
    ll, w, mu, sd = best; nparam = 3 * k - 1
    o = np.argsort(mu)
    return dict(loglik=round(float(ll), 3), bic=round(float(-2 * ll + nparam * np.log(n)), 2), aic=round(float(-2 * ll + 2 * nparam), 2),
                weights=[round(float(v), 3) for v in w[o]], means_log=[round(float(v), 3) for v in mu[o]],
                means_natural=None, sds=[round(float(v), 3) for v in sd[o]])
def modality(v, expo=False):
    v = v[np.isfinite(v) & (v > 0)]; lx = np.log(v)
    g1 = gmm1d(lx, 1); g2 = gmm1d(lx, 2)
    for g in (g1, g2): g["means_natural"] = [round(float(np.exp(x)), 4) for x in g["means_log"]]
    return dict(n=int(len(lx)), gmm1=g1, gmm2=g2, delta_bic_1_minus_2=round(g1["bic"] - g2["bic"], 2),
                shapiro_log_p=round(float(stats.shapiro(lx).pvalue), 4), note="delta BIC > 0 favours 2 components; > 6 is strong evidence")

METRICS = [("length_kb", "length_kb"), ("pyrhoYRI_cM", "pyrhoYRI_cM"), ("decode2019_cM", "decode2019_cM"),
           ("length_age_years_pyrho", "length_age_years_pyrho"), ("length_age_years_decode", "length_age_years_decode"),
           ("midpoint_length_kb", "midpoint_length_kb"), ("midpoint_length_age_years_pyrho", "midpoint_length_age_years_pyrho")]
res = dict(status="UNTESTED HYPOTHESIS", n_mystery_catalog=len(m), n_denisovan_looking=len(d),
           n_mystery_overlap_clusters=len(mrep), overlapping_catalog_entries={str(k): v for k, v in clusters_multi.items()})
res["distributions"] = {}; res["comparisons_all_134"] = {}; res["comparisons_overlap_merged"] = {}; res["modality"] = {}
for k, kd in METRICS:
    a = col(m, k); b = col(d, kd); ar = col(mrep, k)
    if "decode" in k or "cM" in k:
        pass
    if k in ("decode2019_cM", "length_age_years_decode"):
        a = np.where(col(m, "decode2019_cM") > 0, a, np.nan); ar = np.where(col(mrep, "decode2019_cM") > 0, ar, np.nan)
        b = np.where(col(d, "decode2019_cM") > 0, b, np.nan)
    res["distributions"][k] = dict(mystery_134=desc(a), mystery_overlap_merged=desc(ar), denisovan_looking_34=desc(b))
    res["comparisons_all_134"][k] = cmp(a, b)
    res["comparisons_overlap_merged"][k] = cmp(ar, b)
    res["modality"][k] = dict(mystery_134=modality(a), mystery_overlap_merged=modality(ar), denisovan_looking_34=modality(b),
                              pooled_mystery_plus_denisovan_looking=modality(np.r_[a, b]))
# pooled 2-component assignment check: do the two sets fall in different components?
res["censored_at_window_edge"] = dict(mystery=[r["id"] for r in m if r["left_censored_at_window_edge"] == "True" or r["right_censored_at_window_edge"] == "True"],
                                      denisovan_looking=[r["id"] for r in d if r["left_censored_at_window_edge"] == "True" or r["right_censored_at_window_edge"] == "True"])
res["decode_map_zero_or_missing"] = dict(mystery=[r["id"] for r in m if not fl(r["decode2019_cM"]) > 0],
                                         denisovan_looking=[r["id"] for r in d if not fl(r["decode2019_cM"]) > 0])
# sensitivity: drop censored
mc = [r for r in m if r["id"] not in res["censored_at_window_edge"]["mystery"]]
res["sensitivity_excluding_censored_mystery"] = {k: cmp(col(mc, k), col(d, k)) for k in ("length_kb", "pyrhoYRI_cM", "length_age_years_pyrho")}
# ratio of medians of ages with bootstrap CI
rng = np.random.default_rng(7)
def boot_ratio(a, b, n=5000):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]; out = []
    for _ in range(n):
        out.append(np.median(rng.choice(a, len(a))) / np.median(rng.choice(b, len(b))))
    return [round(float(np.quantile(out, .025)), 3), round(float(np.quantile(out, .975)), 3)]
for k in ("length_age_years_pyrho", "length_age_years_decode", "length_kb"):
    a = col(m, k); b = col(d, k)
    if "decode" in k:
        a = a[col(m, "decode2019_cM") > 0]; b = b[col(d, "decode2019_cM") > 0]
    res.setdefault("median_ratio_mystery_over_denisovan_looking", {})[k] = dict(ratio=round(float(np.median(a) / np.median(b)), 3), bootstrap95=boot_ratio(a, b))

# ---- depth
dm = col(m, "depth_age_chimpcal_Ma"); dd = np.array([T2[r["id"]]["t_blk_ord_cal_Ma"] for r in d])
dmr = col(mrep, "depth_age_chimpcal_Ma")
res["depth_split_from_ordinary_africans_chimpcal_Ma"] = dict(mystery_134=desc(dm), mystery_overlap_merged=desc(dmr), denisovan_looking_34=desc(dd),
    comparison_all_134=cmp(dm, dd), comparison_overlap_merged=cmp(dmr, dd),
    n_mystery_ge_6Ma=int((dm >= 6).sum()), n_mystery_ge_4Ma=int((dm >= 4).sum()), n_den_ge_4Ma=int((dd >= 4).sum()),
    mystery_ge_6Ma_list=[(r["id"], r["depth_age_chimpcal_Ma"], r["genes"]) for r in m if fl(r["depth_age_chimpcal_Ma"]) >= 6],
    note="catalog Tier-2 chimp-calibrated split age between the deep African copies and ordinary African copies (same quantity for both sets)")
ddiv_m = col(m, "depth_d_blk_ord_per10kb"); ddiv_d = np.array([T2[r["id"]]["d_blk_ord"] for r in d])
res["depth_d_blk_ord_per10kb"] = dict(mystery_134=desc(ddiv_m), denisovan_looking_34=desc(ddiv_d), comparison=cmp(ddiv_m, ddiv_d))
# correlation depth vs length age within mystery
for k in ("length_age_years_pyrho", "length_kb"):
    rho, p = stats.spearmanr(dm, col(m, k)); res.setdefault("mystery_depth_vs_length", {})[k] = dict(spearman_rho=round(float(rho), 3), p=round(float(p), 4))
# old-depth subset vs rest (lengths)
old = dm >= 4
res["mystery_depth_ge4Ma_vs_lt4Ma_length_age_pyrho"] = cmp(col(m, "length_age_years_pyrho")[old], col(m, "length_age_years_pyrho")[~old])

# ---- geography
def geo_summary(rows, prefix=""):
    out = {}
    subs = ["YRI", "ESN", "GWD", "MSL", "LWK"]
    n5 = np.array([int(r[prefix + "n_1KG_AFR_subpops_with_deep_copy"]) for r in rows])
    out["present_in_all_5_1KG_AFR_subpops_YRI_ESN_GWD_MSL_LWK"] = int((n5 == 5).sum()); out["n"] = len(rows)
    west = np.array([np.mean([fl(r[prefix + "freq_deep_%s" % s]) for s in ("YRI", "ESN", "GWD", "MSL")]) for r in rows])
    lwk = np.array([fl(r[prefix + "freq_deep_LWK"]) for r in rows])
    out["median_freq_deep_west_YRI_ESN_GWD_MSL"] = round(float(np.median(west)), 4); out["median_freq_deep_LWK_east"] = round(float(np.median(lwk)), 4)
    out["median_west_to_east_ratio"] = round(float(np.median(west / np.where(lwk > 0, lwk, np.nan))), 3)
    out["n_west_at_least_2x_east"] = int(np.nansum(west >= 2 * lwk)); out["n_east_at_least_2x_west"] = int(np.nansum(lwk >= 2 * west))
    out["median_freq_by_subpop"] = {s: round(float(np.median([fl(r[prefix + "freq_deep_%s" % s]) for r in rows])), 4) for s in subs}
    hg = ["San", "Mbuti", "Biaka"]
    nh = np.array([int(r[prefix + "n_hunter_gatherer_groups_with_deep_copy"]) for r in rows])
    out["hunter_gatherer_groups_with_deep_copy_counts"] = {str(k): int(v) for k, v in sorted(Counter(nh).items())}
    out["present_in_any_hunter_gatherer_group"] = int((nh > 0).sum()); out["present_in_all_3_hunter_gatherer_groups"] = int((nh == 3).sum())
    out["present_by_hunter_gatherer_group"] = {s: int(sum(fl(r[prefix + "freq_deep_%s" % s]) > 0 for r in rows)) for s in hg}
    out["median_freq_by_hunter_gatherer_group"] = {s: round(float(np.median([fl(r[prefix + "freq_deep_%s" % s]) for r in rows])), 4) for s in hg}
    for g in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID"):
        c = np.array([int(r[prefix + "carriers_%s" % g]) for r in rows])
        out["nonAfrican_%s" % g] = dict(stretches_with_any_carrier=int((c >= 1).sum()), stretches_with_2plus_carriers=int((c >= 2).sum()),
                                        stretches_with_carrier_freq_ge_1pct=int(sum(fl(r[prefix + "carrier_freq_%s" % g]) >= 0.01 for r in rows)),
                                        max_carriers=int(c.max()))
    c = np.array([int(r[prefix + "carriers_1KG_nonAFR_EUR_EAS_SAS_AMR"]) for r in rows])
    out["nonAfrican_1KG_EUR_EAS_SAS_AMR"] = dict(stretches_with_any_carrier=int((c >= 1).sum()), stretches_with_2plus_carriers=int((c >= 2).sum()), max_carriers=int(c.max()))
    euras = np.array([int(r[prefix + "carriers_EUR"]) + int(r[prefix + "carriers_EAS"]) + int(r[prefix + "carriers_SAS"]) for r in rows])
    out["nonAfrican_EUR_EAS_SAS_combined"] = dict(stretches_with_any_carrier=int((euras >= 1).sum()), stretches_with_2plus_carriers=int((euras >= 2).sum()),
        stretches_with_10plus_carriers=int((euras >= 10).sum()),
        list_2plus=[(r["id"][16:] if r["id"] != "CTRL_MUC7" else r["id"], int(e)) for r, e in zip(rows, euras) if e >= 2])
    out["n_haps_by_group"] = {g: int(rows[0][prefix + "n_haps_%s" % g]) for g in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID")}
    return out
res["geography_mystery_134"] = geo_summary(m)
d34 = [g34[r["id"]] for r in d]
res["geography_denisovan_looking_34"] = geo_summary(d34)
res["geography_denisovan_looking_34_unpolarised_diag"] = geo_summary(d34, "unpol_")
# fisher tests for sharing
def fisher(k1, n1, k2, n2):
    odd, p = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]]); return dict(mystery="%d/%d" % (k1, n1), denisovan_looking="%d/%d" % (k2, n2), odds_ratio=round(float(odd), 3), p=round(float(p), 4))
gm = res["geography_mystery_134"]; gd = res["geography_denisovan_looking_34"]
res["geography_tests"] = dict(
    present_in_any_hunter_gatherer=fisher(gm["present_in_any_hunter_gatherer_group"], gm["n"], gd["present_in_any_hunter_gatherer_group"], gd["n"]),
    present_in_all_3_hunter_gatherers=fisher(gm["present_in_all_3_hunter_gatherer_groups"], gm["n"], gd["present_in_all_3_hunter_gatherer_groups"], gd["n"]),
    EUR_EAS_SAS_2plus_carriers=fisher(gm["nonAfrican_EUR_EAS_SAS_combined"]["stretches_with_2plus_carriers"], gm["n"], gd["nonAfrican_EUR_EAS_SAS_combined"]["stretches_with_2plus_carriers"], gd["n"]),
    freq_deep_all_african=cmp(col(m, "freq_deep_all_african"), np.array([fl(x["freq_deep_all_african"]) for x in d34])))
# length comparison for mystery stretches shared outside Africa vs not
euras = np.array([int(r["carriers_EUR"]) + int(r["carriers_EAS"]) + int(r["carriers_SAS"]) for r in m])
res["mystery_shared_outside_africa_vs_not__length_age_pyrho"] = cmp(col(m, "length_age_years_pyrho")[euras >= 2], col(m, "length_age_years_pyrho")[euras < 2])
res["mystery_shared_outside_africa_vs_not__depth_Ma"] = cmp(dm[euras >= 2], dm[euras < 2])
hg_any = np.array([int(r["n_hunter_gatherer_groups_with_deep_copy"]) > 0 for r in m])
res["mystery_in_hunter_gatherers_vs_not__length_age_pyrho"] = cmp(col(m, "length_age_years_pyrho")[hg_any], col(m, "length_age_years_pyrho")[~hg_any])
res["mystery_in_hunter_gatherers_vs_not__depth_Ma"] = cmp(dm[hg_any], dm[~hg_any])

# check3b earlier geography for the 134 (independent earlier scoring) for cross-check
c3 = {}
for l in open(CAT + "followup/results/check3b_neither_freq.jsonl"):
    x = json.loads(l); c3[x["id"]] = x
ok = [x for x in c3.values() if x.get("status") == "ok"]
res["crosscheck_check3b_neither_freq"] = dict(n_ok=len(ok), not_scored=[k for k, x in c3.items() if x.get("status") != "ok"],
    present_by_group={g: sum(1 for x in ok if x["freq"][g][0] > 0) for g in ("1KG_YRI", "1KG_ESN", "1KG_GWD", "1KG_MSL", "1KG_LWK", "HGDP_San", "HGDP_Mbuti", "HGDP_Biaka", "OOA")},
    loci_with_any_OOA_carrier=sum(1 for x in ok if x["freq"]["OOA"][0] > 0))

# write table
fields = ["tract_overlap_cluster", "n_catalog_entries_in_overlap_cluster", "overlap_cluster_representative"] + [k for k in m[0] if k not in ("tract_overlap_cluster", "n_catalog_entries_in_overlap_cluster", "overlap_cluster_representative")]
with open(O + "mystery_134_table.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore"); wr.writeheader(); wr.writerows(m)
json.dump(res, open(O + "scratch/stats_mystery_134.json", "w"), indent=1)
print(json.dumps({k: res[k] for k in res if k not in ("modality",)}, indent=1)[:20000])
