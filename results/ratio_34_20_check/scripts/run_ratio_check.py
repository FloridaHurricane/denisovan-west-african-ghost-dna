#!/usr/bin/env python3
"""GD-89 Test D: check the 34:20 Denisovan-matching vs Neanderthal-only split in the 203-stretch catalog.
Uses only local files. UNTESTED HYPOTHESIS WORK."""
import json, csv, glob, os, collections
import numpy as np
from scipy.stats import binomtest, fisher_exact
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

G = "/workspace/ghost-dna/"
CAT = G + "catalog/"
OUT = CAT + "ratio_34_20_check/"
os.makedirs(OUT, exist_ok=True)

t1 = {json.loads(l)["id"]: json.loads(l) for l in open(CAT + "results/tier1_eval.jsonl")}
t2 = {}
for f in ["results/tier2_verified.jsonl", "followup/results/check3_neither_tier2.jsonl"]:
    for l in open(CAT + f):
        x = json.loads(l); t2.setdefault(x["id"], x)
c203 = list(csv.DictReader(open(G + "trace-zenodo/catalog203.tsv"), delimiter="\t"))
CATS = ["Denisovan-looking", "Neanderthal-only", "both", "neither"]

def bp(k, n):
    return float(binomtest(k, n, 0.5).pvalue) if n > 0 else None

# ---------------- Test D1 ----------------
print("loaded", flush=True)
d1 = {"how_africa_restriction_was_enforced": [
    "Candidate discovery (catalog/tier1_scan.py, from followup/stageZ5/results/sites_2kb.npz): windows were picked by density of Africa-only variants, i.e. variants with AFR frequency >=10% (or >=8%) and EUR = EAS = SAS = 0% (columns afr10_ooa0 / afr08_ooa0). So the outside-Africa filter was applied at the variant level BEFORE any archaic scoring.",
    "Block definition (tier1_scan.py): the deep block is built from Africa-private markers (AFR >= 2.5% and OOA <= 1%, or the mirror), so a block whose marker letters are common outside Africa cannot be defined.",
    "Block-level outside-Africa cutoff: f_blk_ooa <= 1.5% (catalog/followup/check3a_neither_tier2.py; catalog README)."]}

# 1a. block-level ladder on the 460 Tier-1 windows
ok = [x for x in t1.values() if "f_blk_ooa" in x]
lad = []
for cut, lab in [(0.0, "strict 0%"), (0.005, "<=0.5%"), (0.01, "<=1%"), (0.015, "<=1.5% (original)"), (0.02, "<=2%"), (0.05, "<=5%"), (1.0, "unfiltered")]:
    row = {"cutoff": lab, "tier1_callable_windows_passing": sum(x["f_blk_ooa"] <= cut + 1e-12 for x in ok)}
    cnt = collections.Counter(x["cat"] for x in c203 if t1[x["id"]]["f_blk_ooa"] <= cut + 1e-12)
    for k in CATS: row[k] = cnt[k]
    row["binom_p_Den_vs_Nea"] = bp(cnt["Denisovan-looking"], cnt["Denisovan-looking"] + cnt["Neanderthal-only"])
    a, b = cnt["Denisovan-looking"], cnt["Neanderthal-only"]
    row["fisher_p_vs_original"] = float(fisher_exact([[a, b], [34, 20]])[1])
    lad.append(row)
d1["block_level_ladder_catalog203"] = lad
d1["tier1_f_blk_ooa_distribution"] = {str(k): v for k, v in collections.Counter(x["f_blk_ooa"] for x in ok).items()}
d1["tier1_callable"] = len(ok)

# 1b. discovery-level ladder: rebuild the candidate plan with relaxed OOA columns (window counts only; no archaic labels exist)
z = np.load(G + "followup/stageZ5/results/sites_2kb.npz")
CH = [str(i) for i in range(1, 23)]
def pick(nb, col, thresh, min_snv):
    out = []
    for ch in CH:
        arr = z["chr" + ch].astype(np.int32)
        cs = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(arr, axis=0)])
        w = cs[nb:] - cs[:-nb]; v = w[:, col]
        idx = np.where((v >= thresh) & (w[:, 0] >= min_snv))[0]
        order = idx[np.argsort(-v[idx], kind="stable")]
        blocked = np.zeros(len(w), bool)
        for i in order:
            if blocked[i]: continue
            blocked[max(0, i - nb + 1): i + nb] = True
            out.append((ch, int(i * 2000), int((i + nb) * 2000)))
    return out
def ov(a, b): return a[0] == b[0] and not (a[2] <= b[1] or b[2] <= a[1])
def plan(col):
    p = []
    for nb, thr, ms in [(17, 50, 150), (10, 42, 100), (17, 65, 150)]:
        for it in pick(nb, col, thr, ms):
            if not any(ov(it, u) for u in p): p.append(it)
    return p
orig = [(x["ch"], x["pos0"], x["pos1"]) for x in t1.values()]
print("D1a done", flush=True)
cols = [(1, "OOA = 0% (afr10_ooa0, original main rule)"), (3, "mean OOA <= 1% (afr08_ooa01)"),
        (4, "mean OOA <= 3% (afr08_ooa03)"), (5, "mean OOA <= 5% (afr10_ooa05)"),
        (6, "AFR - OOA >= 15% and OOA <= 15% (afr_diff15)")]
disc = []
catwin = {k: [(x["ch"], int(x["pos0"]), int(x["pos1"])) for x in c203 if x["cat"] == k] for k in CATS}
for col, lab in cols:
    p = plan(col); print("plan", col, len(p), flush=True)
    row = {"discovery_rule": lab, "candidate_windows": len(p),
           "original_460_windows_overlapped": sum(any(ov(o, q) for q in p) for o in orig),
           "new_windows_never_scored_for_archaic_match": sum(not any(ov(o, q) for o in orig) for q in p)}
    for k in CATS:
        row["catalog_" + k + "_overlapped"] = sum(any(ov(o, q) for q in p) for o in catwin[k])
    disc.append(row)
d1["discovery_level_ladder_window_counts"] = disc
d1["discovery_note"] = ("Relaxing the discovery rule adds thousands of windows, but none of them was ever scored against the Denisovan or "
    "Neanderthal genomes, and no archaic genotype files are stored on disk, so Denisovan/Neanderthal counts cannot be recomputed for them "
    "without new downloads. The pre-OOA-filter candidate table with archaic labels does not exist on disk.")

# 1c. chr19-22 dense baseline (followup6): block-level f_ooa, all 34-kb windows, no archaic labels
W = []
for ch in ["19", "20", "21", "22"]:
    W += json.load(open(CAT + "followup6/baseline/results/dense_real_chr%s.json" % ch))["windows"]
dense = []
for key in ["U", "M"]:
    okd = [x for x in W if "f_ooa" in x.get(key, {})]
    f = np.array([x[key]["f_ooa"] for x in okd]); d = np.array([x[key]["dbo10"] for x in okd])
    for cut, lab in [(0.0, "strict 0%"), (0.005, "<=0.5%"), (0.01, "<=1%"), (0.02, "<=2%"), (0.05, "<=5%"), (1.0, "unfiltered")]:
        m = f <= cut + 1e-12
        dense.append({"mask": "unmasked" if key == "U" else "archaic+strict masked", "cutoff": lab,
                      "windows_with_block": int(m.sum()), "deep_dbo10_ge28": int((m & (d >= 28)).sum())})
d1["dense_chr19_22_block_ooa_ladder"] = dense
d1["dense_note"] = "Dense chr19-22 windows carry block depth and outside-Africa frequency but no archaic matching, so they cannot split Denisovan vs Neanderthal."

# ---------------- Test D2 ----------------
def cls(den_adv, nea_adv, den_vs_nea):
    # Tier-1 distance rule (catalog/tier1_scan.py), applied to one Neanderthal at a time
    if den_adv >= 6.0 and nea_adv < 4.0 and den_vs_nea >= 4.0: return "Den"
    if nea_adv >= 6.0 and den_adv < 4.0 and den_vs_nea <= -4.0: return "Nea"
    if den_adv >= 6.0 and nea_adv >= 6.0:
        if den_vs_nea >= 5.0: return "Den"
        if den_vs_nea <= -5.0: return "Nea"
        return "Both"
    if den_adv >= 6.0 or nea_adv >= 6.0: return "Den" if den_vs_nea > 0 else "Nea"
    return "Neither"

d2 = {}
d2["exact_binomial_34_vs_20_two_sided"] = bp(34, 54)
rules = {}
per_locus = []
for x in c203:
    r = t2[x["id"]]
    rec = {"id": x["id"], "catalog_cat": x["cat"]}
    dv, da = r["vin_adv"], r["alt_adv"]
    rec["vs_Vindija"] = cls(r["den_adv"], dv, r["d_blk_vin"] - r["d_blk_den"])
    rec["vs_AltaiNea"] = cls(r["den_adv"], da, r["d_blk_alt"] - r["d_blk_den"])
    if dv >= da: na, nd = dv, r["d_blk_vin"]
    else: na, nd = da, r["d_blk_alt"]
    rec["vs_union_Vin_AltaiNea_closest"] = cls(r["den_adv"], na, nd - r["d_blk_den"])
    # nearer Neanderthal (smaller distance) = union-like "any Neanderthal"
    if r["d_blk_vin"] <= r["d_blk_alt"]: na, nd = dv, r["d_blk_vin"]
    else: na, nd = da, r["d_blk_alt"]
    rec["vs_nearer_of_Vin_AltaiNea"] = cls(r["den_adv"], na, nd - r["d_blk_den"])
    per_locus.append(rec)
for key in ["vs_Vindija", "vs_AltaiNea", "vs_union_Vin_AltaiNea_closest", "vs_nearer_of_Vin_AltaiNea"]:
    cnt = collections.Counter(r[key] for r in per_locus)
    xt = {k: dict(collections.Counter(r[key] for r in per_locus if r["catalog_cat"] == k)) for k in CATS}
    rules[key] = {"counts": {k: cnt[k] for k in ["Den", "Nea", "Both", "Neither"]},
                  "binom_p_Den_vs_Nea": bp(cnt["Den"], cnt["Den"] + cnt["Nea"]),
                  "by_catalog_category": xt}
d2["distance_rule_1on1_joint_callable"] = rules
d2["distance_rule_note"] = ("Tier-2 distances d_blk_den, d_blk_vin, d_blk_alt were computed on the same jointly callable bases "
    "(called in Denisovan AND Vindija AND Altai Neanderthal; tier2_verify.py joint3), so callable-mask differences between these three "
    "genomes cannot bias this comparison. Chagyrskaya was not part of Tier 2 and has no genome-wide distances stored.")
# Neanderthal overlap
agree = {}
for k in CATS + ["all"]:
    rows = [t2[x["id"]] for x in c203 if k == "all" or x["cat"] == k]
    v = np.array([r["vin_adv"] for r in rows]); a = np.array([r["alt_adv"] for r in rows])
    dd = np.array([r["d_blk_den"] for r in rows]); dvv = np.array([r["d_blk_vin"] for r in rows]); daa = np.array([r["d_blk_alt"] for r in rows])
    agree[k] = {"n": len(rows), "corr_vin_adv_alt_adv": float(np.corrcoef(v, a)[0, 1]),
                "median_abs_d_vin_minus_d_alt": float(np.median(np.abs(dvv - daa))),
                "median_abs_d_den_minus_nearest_nea": float(np.median(np.abs(dd - np.minimum(dvv, daa)))),
                "same_sign_vin_alt_adv": int((np.sign(v) == np.sign(a)).sum())}
d2["neanderthal_overlap_vin_vs_altai"] = agree
# derived sharing sums (Tier-2, union of Vindija/Altai as Neanderthal)
der = {}
for k in CATS:
    rows = [t2[x["id"]] for x in c203 if x["cat"] == k]
    der[k] = {"sum_der_den_only": int(sum(r["der_den_only"] for r in rows)), "sum_der_nea_only": int(sum(r["der_nea_only"] for r in rows)),
              "sum_der_both": int(sum(r["der_both"] for r in rows))}
d2["tier2_derived_sharing_sums"] = der

# site-level on the 34 Denisovan-looking stretches (core tables with Den, Vindija, Altai Nea, Chagyrskaya)
C34 = CAT + "denisovan_origin/scratch/step34/"
B = np.array([65, 67, 71, 84])
site_rows = []
pool = collections.Counter()
for f in sorted(glob.glob(C34 + "core_*.npz")):
    nm = os.path.basename(f)[5:-4]; z = np.load(f)
    blk = z["blk_al"]; der_m = z["diag"] & (blk != z["anc"])
    def car(g): return g[:, 0] > 0, (g[:, 0] == blk) | (g[:, 1] == blk)
    dc, dcar = car(z["den"]); vc, vcar = car(z["vin"]); ac, acar = car(z["altnea"])
    ch = z["chag_cnt"]; chc = ch.sum(1) >= 3
    chcar = (ch == blk[:, None]).sum(1) / np.maximum(ch.sum(1), 1) >= 0.5
    row = {"id": nm, "n_derived_diag": int(der_m.sum()), "tier2_der_den_only": t2[nm]["der_den_only"], "tier2_der_nea_only": t2[nm]["der_nea_only"]}
    nea_car = (vc & vcar) | (ac & acar)
    m = der_m & dc
    row["replica_union_den_only"] = int((m & dcar & ~nea_car).sum()); row["replica_union_nea_only"] = int((m & ~dcar & nea_car).sum())
    for name, cc, ccar in [("Vindija", vc, vcar), ("AltaiNea", ac, acar), ("Chagyrskaya", chc, chcar), ("union_3Nea", vc | ac | chc, (vc & vcar) | (ac & acar) | (chc & chcar))]:
        mm = der_m & dc & cc  # shared callable: Denisovan AND this Neanderthal
        a = int((mm & dcar & ~ccar).sum()); b = int((mm & ~dcar & ccar).sum())
        row[name + "_den_only"] = a; row[name + "_nea_only"] = b
        row[name + "_shared_callable_derived_sites"] = int(mm.sum())
        pool[name + "_den_only"] += a; pool[name + "_nea_only"] += b
    # Neanderthal genotype agreement at derived diagnostic sites
    m = der_m & vc & ac
    pool["vin_alt_both_called"] += int(m.sum()); pool["vin_alt_same_genotype"] += int((m & (np.sort(z["vin"], 1) == np.sort(z["altnea"], 1)).all(1)).sum())
    chb = B[ch.argmax(1)]
    for nmn, cc, g in [("vin", vc, z["vin"]), ("alt", ac, z["altnea"])]:
        m = der_m & cc & chc
        pool[nmn + "_chag_both_called"] += int(m.sum()); pool[nmn + "_chag_same"] += int((m & ((g[:, 0] == chb) | (g[:, 1] == chb))).sum())
    pool["derived_diag"] += int(der_m.sum()); pool["den_called"] += int((der_m & dc).sum()); pool["vin_called"] += int((der_m & vc).sum())
    pool["alt_called"] += int((der_m & ac).sum()); pool["chag_called"] += int((der_m & chc).sum())
    site_rows.append(row)
site = {"n_stretches": len(site_rows), "pooled": {k: int(v) for k, v in pool.items()}}
for name in ["Vindija", "AltaiNea", "Chagyrskaya", "union_3Nea"]:
    site[name + "_stretches_still_den_only_rule"] = sum(r[name + "_den_only"] >= 5 and r[name + "_den_only"] > 2 * r[name + "_nea_only"] for r in site_rows)
    site[name + "_stretches_nea_only_ge_den"] = sum(r[name + "_nea_only"] >= r[name + "_den_only"] for r in site_rows)
site["replica_union_matches_tier2"] = {"replica_sum_den_only": sum(r["replica_union_den_only"] for r in site_rows),
                                       "tier2_sum_den_only": sum(r["tier2_der_den_only"] for r in site_rows),
                                       "replica_sum_nea_only": sum(r["replica_union_nea_only"] for r in site_rows),
                                       "tier2_sum_nea_only": sum(r["tier2_der_nea_only"] for r in site_rows)}
site["note"] = ("Per-site archaic calls are stored only for the 34 Denisovan-looking stretches (catalog/denisovan_origin/scratch/step34/core_*.npz). "
                "The 20 Neanderthal-only, 15 both and 134 neither stretches have only Tier-2 summary numbers on disk.")
d2["site_level_34_denisovan_looking"] = site

with open(OUT + "d2_per_locus_distance_rule.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(per_locus[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(per_locus)
with open(OUT + "d2_site_level_34.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(site_rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(site_rows)

summary = {"task": "GD-89 Test D: 34:20 Denisovan-matching vs Neanderthal-only split", "framing": "untested hypothesis",
           "catalog": dict(collections.Counter(x["cat"] for x in c203)), "test_D1": d1, "test_D2": d2,
           "sources": ["trace-zenodo/catalog203.tsv", "catalog/results/tier1_eval.jsonl", "catalog/results/tier2_verified.jsonl",
                       "catalog/followup/results/check3_neither_tier2.jsonl", "followup/stageZ5/results/sites_2kb.npz (1000 Genomes Phase 3 sites)",
                       "catalog/followup6/baseline/results/dense_real_chr19-22.json",
                       "catalog/denisovan_origin/scratch/step34/core_*.npz (Altai Denisovan, Vindija 33.19, Altai Neanderthal VCFs and Chagyrskaya 8 reads, MPI-EVA)",
                       "1000 Genomes Project Consortium 2015 Nature; Meyer et al. 2012; Prufer et al. 2014, 2017; Mafessoni et al. 2020 (Chagyrskaya)"]}
json.dump(summary, open(OUT + "summary.json", "w"), indent=1)

# summary.tsv
with open(OUT + "summary.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["test", "setting", "Denisovan-matching", "Neanderthal-only", "both", "neither", "p_value", "note"])
    for r in lad:
        w.writerow(["D1 block-level OOA cutoff", r["cutoff"], r["Denisovan-looking"], r["Neanderthal-only"], r["both"], r["neither"],
                    "%.4g" % r["binom_p_Den_vs_Nea"], "Tier-1 windows passing: %d" % r["tier1_callable_windows_passing"]])
    for r in disc:
        w.writerow(["D1 discovery-level OOA rule (window counts)", r["discovery_rule"], "", "", "", "", "",
                    "candidate windows %d; original windows overlapped %d; new unscored windows %d" % (r["candidate_windows"], r["original_460_windows_overlapped"], r["new_windows_never_scored_for_archaic_match"])])
    for r in dense:
        w.writerow(["D1 dense chr19-22 block OOA ladder (%s)" % r["mask"], r["cutoff"], "", "", "", "", "",
                    "windows with block %d; deep dbo10>=28 %d; no archaic labels" % (r["windows_with_block"], r["deep_dbo10_ge28"])])
    w.writerow(["D2 catalog original (union of Neanderthals)", "34 vs 20", 34, 20, 15, 134, "%.4g" % d2["exact_binomial_34_vs_20_two_sided"], "two-sided exact binomial vs 1:1"])
    for key, v in rules.items():
        c_ = v["counts"]
        w.writerow(["D2 distance rule on joint callable bases", key, c_["Den"], c_["Nea"], c_["Both"], c_["Neither"], "%.4g" % v["binom_p_Den_vs_Nea"], "Tier-1 distance rule re-applied"])
    for name in ["Vindija", "AltaiNea", "Chagyrskaya", "union_3Nea"]:
        p_ = site["pooled"]
        w.writerow(["D2 site-level, 34 Denisovan-looking only, shared callable", "Denisovan vs " + name,
                    site[name + "_stretches_still_den_only_rule"], site[name + "_stretches_nea_only_ge_den"], "", "", "",
                    "pooled derived sites: Den-only %d, Nea-only %d" % (p_[name + "_den_only"], p_[name + "_nea_only"])])

# chart
fig, (axA, axB) = plt.subplots(1, 2, figsize=(13, 5.2))
labs = [r["cutoff"] for r in lad]
xs = np.arange(len(labs)); wdt = 0.2
for i, (k, col) in enumerate([("Denisovan-looking", "#c0392b"), ("Neanderthal-only", "#2c6fbb"), ("both", "#7f8c8d"), ("neither", "#bdc3c7")]):
    vals = [r[k] for r in lad]
    axA.bar(xs + (i - 1.5) * wdt, vals, wdt, label=k, color=col)
    for xx, v in zip(xs + (i - 1.5) * wdt, vals): axA.text(xx, v + 1.5, str(v), ha="center", fontsize=7.5)
axA.set_xticks(xs); axA.set_xticklabels(labs, fontsize=8.5)
axA.set_xlabel("Outside-Africa share of the deep block (cutoff)")
axA.set_ylabel("Stretches in the 203 catalog")
axA.set_ylim(0, 160)
axA.set_title("A. Relaxing the outside-Africa cutoff\n34 / 20 / 15 stay the same at every step\n(strict 0% drops 2 neither stretches: 132)", fontsize=10.5)
axA.legend(fontsize=8, loc="center left", bbox_to_anchor=(0.0, 0.55))
axA.text(0.98, 0.62, "All 407 callable Tier-1 windows have\noutside-Africa block share <= 0.47%.\nThe Africa-only rule was applied earlier,\nwhen candidate windows were picked;\nthose extra windows were never\ncompared with archaic genomes.",
         transform=axA.transAxes, ha="right", va="top", fontsize=8, bbox=dict(fc="#fdf6e3", ec="#999"))

names = ["Original catalog\n(union of Neanderthals)", "Denisovan vs\nVindija Neanderthal", "Denisovan vs\nAltai Neanderthal", "Denisovan vs nearer of\nVindija / Altai Nea."]
den = [34, rules["vs_Vindija"]["counts"]["Den"], rules["vs_AltaiNea"]["counts"]["Den"], rules["vs_nearer_of_Vin_AltaiNea"]["counts"]["Den"]]
nea = [20, rules["vs_Vindija"]["counts"]["Nea"], rules["vs_AltaiNea"]["counts"]["Nea"], rules["vs_nearer_of_Vin_AltaiNea"]["counts"]["Nea"]]
xs = np.arange(len(names))
axB.bar(xs - 0.18, den, 0.36, color="#c0392b", label="Denisovan-matching")
axB.bar(xs + 0.18, nea, 0.36, color="#2c6fbb", label="Neanderthal-only")
for xx, v in zip(xs - 0.18, den): axB.text(xx, v + 0.4, str(v), ha="center", fontsize=9)
for xx, v in zip(xs + 0.18, nea): axB.text(xx, v + 0.4, str(v), ha="center", fontsize=9)
ps = [d2["exact_binomial_34_vs_20_two_sided"], rules["vs_Vindija"]["binom_p_Den_vs_Nea"], rules["vs_AltaiNea"]["binom_p_Den_vs_Nea"], rules["vs_nearer_of_Vin_AltaiNea"]["binom_p_Den_vs_Nea"]]
for xx, p in zip(xs, ps): axB.text(xx, 40, "p = %.3f" % p, ha="center", fontsize=8.5)
axB.set_xticks(xs); axB.set_xticklabels(names, fontsize=8.5)
axB.set_ylim(0, 46); axB.set_ylabel("Stretches (203 catalog, distance rule)")
axB.set_title("B. One Denisovan vs one Neanderthal, same callable bases\n(Chagyrskaya: stored only for the 34 Denisovan-looking stretches)", fontsize=10.5)
axB.legend(fontsize=8, loc="upper right")
fig.suptitle("Test D: the 34 : 20 Denisovan-matching vs Neanderthal-only split (untested hypothesis)", fontsize=12)
fig.tight_layout()
fig.savefig(OUT + "ratio_34_20_check.png", dpi=150)
print(json.dumps({"D1": lad, "disc": disc, "binom": d2["exact_binomial_34_vs_20_two_sided"],
                  "rules": {k: (v["counts"], v["binom_p_Den_vs_Nea"]) for k, v in rules.items()},
                  "site": {k: v for k, v in site.items() if k != "note"}, "agree": agree, "der": der, "dense": dense}, indent=1, default=str))
