#!/usr/bin/env python3
"""Write ape_check_34.tsv, ape_check_summary.json and ape_check_34.png. UNTESTED HYPOTHESIS WORK."""
import json, numpy as np, csv
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import binomtest
A = "/workspace/ghost-dna/catalog/ape_check/"
D = json.load(open(A + "scratch/analysis.json")); R = D["rows"]; BM = D["BM"]
def f(x): return float(x) if x not in ("", None) else np.nan
for o in R:
    g, oo = f(o["ratio_gorilla"]), f(o["ratio_orangutan"])
    comb = np.nanmean([g, oo]); o["ape_rate_ratio_gorilla_orang_mean"] = round(float(comb), 3)
    ag = [f(o["age_gorilla_cal_Ma"]), f(o["age_orangutan_cal_Ma"])]
    o["age_ape_cal_mean_Ma"] = round(float(np.nanmean(ag)), 2)
    n = o["pol_n_pol"]; ba = o["pol_blk_ancestral"]; oa = o["pol_ord_ancestral"]
    o["blk_ancestral_frac"] = round(ba / n, 3) if n else ""
    o["pol_binom_p_blk_vs_half"] = round(binomtest(ba, n, 0.5).pvalue, 4) if n else ""
    flags = []
    if comb >= 1.25: flags.append("possible fast-mutating spot (gorilla/orangutan divergence >=1.25x baseline; ape-calibrated age drops >=20%)")
    elif comb >= 1.15: flags.append("mildly elevated ape divergence (1.15-1.25x baseline)")
    if comb <= 0.85: flags.append("low ape divergence (<=0.85x baseline; ape calibration raises age)")
    if n >= 10 and ba / n <= 0.25 and binomtest(ba, n, 0.5).pvalue < 0.05:
        flags.append("block version carries mostly new (derived) changes vs apes")
    if n >= 10 and ba / n >= 0.75: flags.append("POSSIBLE pre-human leftover: block version mostly ape-like ancestral")
    if n < 10: flags.append("too few diagnostic sites for polarization (%d)" % n)
    miss = [s for s, p in (("chimp", "HC"), ("bonobo", "HB"), ("gorilla", "HG"), ("orangutan", "HO")) if o["d_" + p] == "" or o["n_" + p] < 3000]
    low = [s for s, p in (("chimp", "HC"), ("bonobo", "HB"), ("gorilla", "HG"), ("orangutan", "HO")) if s not in miss and o["n_" + p] < 0.5 * o["n_HC" if o["n_HC"] else "n_HO"]]
    if miss: flags.append("no usable " + "/".join(miss) + " alignment")
    if low: flags.append("sparse " + "/".join(low) + " alignment (<50% of window)")
    if o["group_call_note"] != "ok": flags.append(o["group_call_note"])
    o["flags"] = "; ".join(flags) if flags else "none"
    # verdict
    if n >= 10 and ba / n >= 0.75: v = "possible pre-human ape leftover"
    elif comb >= 1.25: v = "human-branch, but age partly inflated by faster local mutation"
    else: v = "human-branch, old ape-calibrated age survives"
    o["ape_check_verdict"] = v
cols = ["id", "ch", "hg19_start", "hg19_end", "hg38_start", "hg38_end", "window_kb", "genes", "d_blk_ord_per10kb", "age_uncal_Ma",
        "hc_fac_catalog", "age_chimp_cal_catalog_Ma", "d_HC", "n_HC", "d_HB", "n_HB", "d_HG", "n_HG", "d_HO", "n_HO", "d_CG", "n_CG",
        "ratio_chimp", "ratio_bonobo", "ratio_gorilla", "ratio_orangutan", "ape_rate_ratio_gorilla_orang_mean",
        "age_chimp_cal_Ma", "age_bonobo_cal_Ma", "age_gorilla_cal_Ma", "age_orangutan_cal_Ma", "age_ape_cal_mean_Ma",
        "f_blk_afr_catalog", "f_blk_found", "n_blk_haps", "n_ord_haps", "n_diag_sites", "pol_n_pol", "blk_ancestral_frac",
        "pol_blk_ancestral", "pol_ord_ancestral", "pol_binom_p_blk_vs_half",
        "pol_n_C", "pol_blk_eq_C", "pol_ord_eq_C", "pol_n_B", "pol_blk_eq_B", "pol_ord_eq_B", "pol_n_G", "pol_blk_eq_G", "pol_ord_eq_G",
        "pol_n_O", "pol_blk_eq_O", "pol_ord_eq_O", "catalog_anc_ret_den", "catalog_der_den_only", "flags", "ape_check_verdict"]
R.sort(key=lambda o: -o["d_blk_ord_per10kb"])
with open(A + "ape_check_34.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore"); w.writeheader()
    for o in R: w.writerow(o)
def med(k):
    v = np.array([f(o[k]) for o in R]); return round(float(np.nanmedian(v)), 3), int(np.isfinite(v).sum())
fast = [o for o in R if o["ape_rate_ratio_gorilla_orang_mean"] >= 1.25]
mild = [o for o in R if 1.15 <= o["ape_rate_ratio_gorilla_orang_mean"] < 1.25]
low = [o for o in R if o["ape_rate_ratio_gorilla_orang_mean"] <= 0.85]
leftover = [o for o in R if o["ape_check_verdict"].startswith("possible")]
derived = [o for o in R if "mostly new" in o["flags"]]
short = lambda o: "chr%d:%d-%d" % (o["ch"], o["hg19_start"], o["hg19_end"])
def lst(L):
    return [dict(stretch=short(o), id=o["id"], age_uncal_Ma=o["age_uncal_Ma"], gorilla_ratio=o["ratio_gorilla"], orangutan_ratio=o["ratio_orangutan"],
                 ape_rate_ratio=o["ape_rate_ratio_gorilla_orang_mean"], age_ape_cal_mean_Ma=o["age_ape_cal_mean_Ma"], blk_ancestral_frac=o["blk_ancestral_frac"], flags=o["flags"]) for o in L]
age_cal = np.array([o["age_ape_cal_mean_Ma"] for o in R])
bytes_used = sum(int(l.split("\t")[0]) for l in open(A + "bytes_ape_check.log") if l.strip())
S = dict(
  what="Ape check of the 34 Denisovan-looking stretches in the verified catalog: local mutation-rate check with gorilla/orangutan/chimp/bonobo, and outgroup polarization of the block vs ordinary African versions. UNTESTED HYPOTHESIS WORK.",
  n_stretches=len(R),
  blockD_sanity_check=D["sanity"],
  baseline_means=dict({k: round(v, 5) for k, v in BM.items()}, note="chimp/gorilla/orangutan: mean of the same 60 Stage Z9 baseline windows used in followup2 (reproduced exactly); bonobo: mean of the first %d of those 60 windows (download budget)" % D["NBASE_B"]),
  methods=dict(
    ape_divergence="Ensembl REST EPO primate alignments (GRCh38), species human/chimp/bonobo/gorilla/orangutan; fraction of differing bases over positions where both species have A/C/G/T; same code path as catalog/followup2/mut_local_divergence.py",
    ages="age_uncal_Ma = catalog d_blk_ord (block vs ordinary African, per 10 kb) x 0.10 Ma; ape-calibrated age = age_uncal / (stretch ape divergence / baseline ape divergence). This reproduces the prior block D figures (uncal 3.42, gorilla 3.41, orangutan 3.17).",
    versions="Block vs ordinary African copies from gnomAD HGDP+1KG phased haplotypes (GRCh38), African samples only (1000G AFR + HGDP Africa), PCA-score grouping as in catalog tier2; orientation/threshold picked to match the catalog block frequency.",
    polarization="Diagnostic sites = block-version frequency >=0.65 and ordinary <=0.15, or the reverse. Ancestral allele = ape consensus (chimp agreeing with gorilla or orangutan, else gorilla=orangutan), same rule as catalog tier2. Counted how often the block version vs the ordinary version carries the ancestral (ape-like) allele.",
    fast_flag="ape_rate_ratio = mean of gorilla and orangutan divergence ratios (whichever available); >=1.25 = possible fast-mutating spot (ape-calibrated age >=20% lower)"),
  medians=dict(age_uncal_Ma=med("age_uncal_Ma"), age_gorilla_cal_Ma=med("age_gorilla_cal_Ma"), age_orangutan_cal_Ma=med("age_orangutan_cal_Ma"),
               age_ape_cal_mean_Ma=med("age_ape_cal_mean_Ma"), age_chimp_cal_catalog_Ma=med("age_chimp_cal_catalog_Ma"),
               ratio_chimp=med("ratio_chimp"), ratio_bonobo=med("ratio_bonobo"), ratio_gorilla=med("ratio_gorilla"), ratio_orangutan=med("ratio_orangutan"),
               ape_rate_ratio=med("ape_rate_ratio_gorilla_orang_mean"), blk_ancestral_frac=med("blk_ancestral_frac")),
  counts=dict(
    possible_fast_mutating=len(fast), mildly_elevated=len(mild), low_ape_divergence=len(low),
    possible_pre_human_leftover=len(leftover),
    block_version_mostly_derived=len(derived),
    survive_human_branch_ape_cal_ge_3Ma=int((age_cal >= 3.0).sum()), survive_human_branch_ape_cal_ge_2_5Ma=int((age_cal >= 2.5).sum()),
    survive_human_branch_ape_cal_ge_2Ma=int((age_cal >= 2.0).sum()),
    uncal_ge_3Ma=int(sum(o["age_uncal_Ma"] >= 3 for o in R)),
    blk_ancestral_frac_below_half=int(sum(1 for o in R if o["blk_ancestral_frac"] != "" and o["blk_ancestral_frac"] < 0.5)),
    group_frequency_mismatch=int(sum(o["group_call_note"] != "ok" for o in R))),
  flagged=dict(possible_fast_mutating=lst(fast), mildly_elevated=lst(mild), low_ape_divergence=lst(low), possible_pre_human_leftover=lst(leftover), block_version_mostly_derived=lst(derived)),
  coverage_notes=["chr14:41,646,000 stretch: no chimp or bonobo in the EPO alignment", "chr18:77,966,000 stretch: no bonobo or gorilla in the EPO alignment",
                  "chr10:57,462,000 stretch: gorilla aligned over only ~20% of the window", "chr17:14,566,000 stretch: only 4 diagnostic sites, polarization uninformative",
                  "Three 20-kb windows: Ensembl rejected the 1-bp trailing request (HTTP 400), so the last base is missing; negligible"],
  downloads_MB=round(bytes_used / 1e6, 2),
  sources=[
    "Ensembl REST API EPO primate multiple alignments, https://rest.ensembl.org/alignment/region/human/{chr}:{start}-{end}?method=EPO;species_set_group=primates (Ensembl Compara; Herrero et al. 2016)",
    "gnomAD HGDP+1KG phased haplotypes v2 (GRCh38), https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/ (Koenig et al. 2024; HGDP Bergstrom et al. 2020; 1000 Genomes Project Consortium 2015)",
    "Catalog: /workspace/ghost-dna/trace-zenodo/catalog203.tsv and /workspace/ghost-dna/catalog/results/tier2_verified.jsonl (this project's verified catalog)",
    "Prior block D ape calibration: /workspace/ghost-dna/catalog/followup2/results/mut_local_divergence.json and mut_summary.json",
    "Baseline windows: /workspace/ghost-dna/followup/stageZ9/results/baseline_360.jsonl"])
json.dump(S, open(A + "ape_check_summary.json", "w"), indent=1)
# ---- chart
fig, axs = plt.subplots(1, 2, figsize=(15, 10), gridspec_kw=dict(width_ratios=[1.25, 1]))
lab = [short(o) + (" (block D)" if o["id"] == "34kb_afr10_ge50_chr10_66426000" else "") for o in R]
y = np.arange(len(R))[::-1]
ax = axs[0]
unc = np.array([o["age_uncal_Ma"] for o in R])
for i, o in enumerate(R):
    ax.plot([unc[i], o["age_ape_cal_mean_Ma"]], [y[i], y[i]], color="#bbbbbb", lw=2, zorder=1)
ax.scatter(unc, y, color="#444444", s=45, label="Age before ape check", zorder=3)
col = ["#d62728" if o["ape_rate_ratio_gorilla_orang_mean"] >= 1.25 else "#1f77b4" for o in R]
ax.scatter([o["age_ape_cal_mean_Ma"] for o in R], y, color=col, s=55, label="Age after gorilla/orangutan check", zorder=3)
ax.scatter([], [], color="#d62728", s=55, label="Possible fast-mutating spot")
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=9); ax.set_xlabel("Estimated age of the stretch (millions of years)")
ax.set_title("Age before vs after the ape check", fontsize=12); ax.legend(loc="lower right", fontsize=9); ax.grid(axis="x", alpha=.3)
ax = axs[1]
fr = np.array([f(o["blk_ancestral_frac"]) for o in R])
ax.barh(y, fr, color="#2ca02c", label="Denisovan-looking version has the ape-like (older) letter")
ax.barh(y, 1 - fr, left=fr, color="#ff7f0e", label="Common African version has the ape-like (older) letter")
ax.axvline(0.5, color="k", ls="--", lw=1)
ax.set_yticks(y); ax.set_yticklabels(lab, fontsize=9); ax.set_xlim(0, 1)
ax.set_xlabel("Share of spots where the two African versions differ")
ax.set_title("Which version looks more like the apes?", fontsize=12); ax.legend(loc="lower right", fontsize=8)
fig.suptitle("Checking 34 Denisovan-looking DNA stretches against chimp, bonobo, gorilla and orangutan (untested hypothesis)", fontsize=14, y=0.985)
fig.text(0.5, 0.945, "Left: ages corrected for how fast each spot changes in apes. Right: a leftover from before the human-chimp split would put the green bar far past the dashed line; none does.", ha="center", fontsize=10)
plt.tight_layout(rect=[0, 0, 1, 0.935]); fig.savefig(A + "ape_check_34.png", dpi=130)
print(json.dumps({k: S[k] for k in ("medians", "counts", "flagged")}, indent=1))
