#!/usr/bin/env python3
"""Analyze Stage Z11 simulation results, compute formal k=0 upper confidence bounds, and determine ruled-out pulse thresholds."""
import glob
import json
import math
import os
import numpy as np
from scipy.stats import norm, hypergeom

RES_DIR = "/workspace/ghost-dna/stageZ11/results"
OUT_JSON = "/workspace/ghost-dna/stageZ11/results/stageZ11_summary.json"
NWIN_GENOME = 2.8e9 / 34000.0  # 82,352.94

# Load all 49 scenario results
data = {}
for fn in sorted(glob.glob(os.path.join(RES_DIR, "*.json"))):
    if fn.endswith("stageZ11_summary.json"):
        continue
    d = json.load(open(fn))
    data[d["name"]] = d

print(f"Loaded {len(data)} scenarios.")

# 1. Empirical vs Uniform & chr10D local map
print("\n=== 1. EMPIRICAL vs UNIFORM RECOMBINATION MAP & CHR10D LOCAL MAP ===")
key_names = [
    "UNIF_ILS_1.00", "UNIF_ILS_0.52", "EMP_ILS_base", "EMP_ILS_chr10D", "EMP_ILS_mu1.5e-8",
    "EMP_MIX_DEN_f0.01_t50ka", "EMP_MIX_DEN_f0.01_t100ka", "EMP_MIX_DEN_f0.01_t150ka",
    "EMP_MIX_DEN_f0.01_t250ka", "EMP_MIX_DEN_f0.01_t150ka_chr10D", "EMP_MIX_DENSIS_f0.01_t150ka",
]
for nm in key_names:
    d = data[nm]
    et = d["expected_tracts_2p8Gb"]
    se = d["expected_tracts_se"]
    print(
        f"{nm:34s} | rec={d['mean_rec_cm_mb']:.2f} | meanA={d['mean_afr_diffs_per_10kb']:.2f} | "
        f"A2.2={et['A_2.2_ooa0']:5.1f}±{se['A_2.2_ooa0']:4.1f}  "
        f"A3.0={et['A_3.0_ooa0']:6.1f}±{se['A_3.0_ooa0']:5.1f}  "
        f"A3.0_05={et['A_3.0_ooa05']:6.1f}±{se['A_3.0_ooa05']:5.1f}  "
        f"A5_d10={et['A_5.0_ooa05_div10']:6.1f}±{se['A_5.0_ooa05_div10']:5.1f}  "
        f"Bchr10={et['B_3.0_ooa0_chr10']:5.1f}±{se['B_3.0_ooa0_chr10']:4.1f}"
    )

for nm in ["EMP_ILS_chr10D", "EMP_MIX_DEN_f0.01_t150ka_chr10D"]:
    d = data[nm]
    print(f"  {nm} EXACT chr10D window p: A3.0={d['chr10D_exact_window_p']['A_3.0_ooa0']:.5f}±{d['chr10D_exact_window_se']['A_3.0_ooa0']:.5f}, "
          f"A5_d10={d['chr10D_exact_window_p']['A_5.0_ooa05_div10']:.5f}, Bchr10={d['chr10D_exact_window_p']['B_3.0_ooa0_chr10']:.5f}")

# 2. Formal k=0 upper 95% confidence bounds (Stage Z5 stratified census + chr22 zero-prefilter census)
print("\n=== 2. FORMAL k=0 UPPER 95% CONFIDENCE BOUNDS ===")
strata = [
    ("S0_ge50", 301, 301),
    ("S1_40_49", 338, 99),
    ("S2_20_39", 2829, 150),
    ("S3_10_19", 7105, 100),
    ("S4_lt10", 49475, 99),
]

def hypergeom_ub95(N, n):
    """Largest integer M <= N such that P(X=0 | N, M, n) >= 0.05."""
    if n >= N:
        return 0
    for M in range(1, N + 1):
        if hypergeom.pmf(0, N, M, n) < 0.05:
            return M - 1
    return N

ub_strata = {}
for sn, N, n in strata:
    ub_hg = hypergeom_ub95(N, n)
    ub_pois = -math.log(0.05) * (N / n)
    ub_strata[sn] = dict(N=N, n=n, sampling_frac=round(n / N, 4), hypergeom_ub95=ub_hg, poisson_ub95=round(ub_pois, 1))
    print(f"  Stratum {sn:10s}: N={N:5d}, n={n:3d} ({100*n/N:5.1f}%) -> exact hypergeom 95% UB = {ub_hg:4d} (Poisson: {ub_pois:6.1f})")

# chr22 zero-prefilter census: 0/1,700 callable 34-kb windows
n_chr22 = 1700
p_chr22_pois = -math.log(0.05) / n_chr22
p_chr22_binom = 1.0 - (0.05 ** (1.0 / n_chr22))
gw_chr22_pois = p_chr22_pois * NWIN_GENOME
gw_chr22_binom = p_chr22_binom * NWIN_GENOME
# Combined chr22 + S4_lt10 (1700 + 99 = 1799 windows on background):
ub_s4_plus_chr22 = hypergeom_ub95(49475, 99 + 1700)
# Homogeneous across all 749 stratified + 1700 chr22 = 2,449 windows:
gw_homog_2449 = (-math.log(0.05) / (749 + 1700)) * NWIN_GENOME

print(f"  chr22 unfiltered (0/1,700): exact Poisson 95% UB = {gw_chr22_pois:.1f} (Clopper-Pearson binomial: {gw_chr22_binom:.1f}) genome-wide (2.8 Gb)")
print(f"  Stratified S0-S3 worst-case (all in S3): {ub_strata['S3_10_19']['hypergeom_ub95']} tracts")
print(f"  Stratified S0-S4 worst-case (all in S4, 749 windows only): {ub_strata['S4_lt10']['hypergeom_ub95']} tracts")
print(f"  Stratified S0-S4 + chr22 pooled into S4 (n_S4_eff=1,799): {ub_s4_plus_chr22} tracts")
print(f"  Homogeneous Poisson (749 + 1,700 = 2,449 windows): {gw_homog_2449:.1f} tracts")

# Simulation-informed stratum distribution q_h for true A_3.0_ooa0 hits
def sim_weighted_ub95(strata_hits_dict, include_chr22_in_s4=False):
    counts = np.array([strata_hits_dict[sn] for sn, _, _ in strata], dtype=float)
    if counts.sum() == 0:
        return None, None
    q = counts / counts.sum()
    # Under Poisson sampling with rate M * q_h in stratum h and detection probability f_h = n_h / N_h:
    # P(all k_h = 0) = exp(-M * sum_h q_h * f_h) = 0.05  ->  M_95 = -ln(0.05) / sum_h (q_h * f_h)
    # Exact without-replacement rate: -sum_h q_h * ln(1 - f_h) (capped for f_h=1: if q_0 > 0, S0 alone gives P=0 for any hit in S0;
    # using Poisson rate sum_h q_h * f_h is the standard conservative Horvitz-Thompson/Poisson likelihood UB!)
    f_h = np.array([
        (n + (1700 if (include_chr22_in_s4 and sn == "S4_lt10") else 0)) / N
        for sn, N, n in strata
    ], dtype=float)
    f_h = np.minimum(f_h, 1.0)
    eff_detect = float(np.sum(q * f_h))
    ub_pois = -math.log(0.05) / eff_detect if eff_detect > 0 else float("inf")
    return {sn: round(float(qv), 4) for (sn, _, _), qv in zip(strata, q)}, round(ub_pois, 1)

q_ils, ub_ils_749 = sim_weighted_ub95(data["EMP_ILS_base"]["strata_A30_hits"], False)
_, ub_ils_pool = sim_weighted_ub95(data["EMP_ILS_base"]["strata_A30_hits"], True)
q_mix, ub_mix_749 = sim_weighted_ub95(data["EMP_MIX_DEN_f0.01_t150ka"]["strata_A30_hits"], False)
_, ub_mix_pool = sim_weighted_ub95(data["EMP_MIX_DEN_f0.01_t150ka"]["strata_A30_hits"], True)
print(f"  Sim-weighted UB (EMP_ILS_base q_h={q_ils}): 749-win={ub_ils_749}, +chr22={ub_ils_pool}")
print(f"  Sim-weighted UB (1% DEN 150ka q_h={q_mix}): 749-win={ub_mix_749}, +chr22={ub_mix_pool}")

# 3. Expanded Admixture Grid & Smallest Distinguishable Pulse
print("\n=== 3. EXPANDED ADMIXTURE GRID (Metric A <=3.0/10kb, 0% OOA; Empirical Map) ===")
ils_m = data["EMP_ILS_base"]["expected_tracts_2p8Gb"]["A_3.0_ooa0"]
ils_se = data["EMP_ILS_base"]["expected_tracts_se"]["A_3.0_ooa0"]

# Primary conservative upper bound for k=0 strict metric: chr22 unfiltered 95% UB = 145.1
# Secondary (empirical-observed ~0-25 upper 95% CI): 18.9 + 1.96*18.4 = 55.0 (or 23.9 + 1.96*18.4 = 60.0)
UB_STRICT_CHR22 = gw_chr22_pois          # 145.1
UB_STRICT_SIMW = ub_mix_pool             # sim-weighted + chr22
UB_OBS_RANGE = 60.0                      # upper 95% CI of observed ~0-25

grid_summary = {"DEN": {}, "BASAL_GHOST": {}}
for donor_tag, prefix in [("DEN", "EMP_MIX_DEN"), ("BASAL_GHOST", "EMP_MIX_BASAL")]:
    print(f"\n--- Donor: {donor_tag} ---")
    for tp in [100, 250, 400, 600]:
        row_info = {}
        line = f"  t={tp:3d}ka: "
        for f in [0.0005, 0.001, 0.0025, 0.005, 0.01]:
            nm = f"{prefix}_f{f}_t{tp}ka"
            d = data[nm]
            m = d["expected_tracts_2p8Gb"]["A_3.0_ooa0"]
            se = d["expected_tracts_se"]["A_3.0_ooa0"]
            # z-score vs empirical ILS baseline (one-sided: pulse > ILS)
            z_ils = (m - ils_m) / math.sqrt(se**2 + ils_se**2)
            # Lower 95% bound of simulated expectation (m - 1.96*se) vs strict UB and obs range
            lo95 = m - 1.96 * se
            excl_chr22 = bool(lo95 > UB_STRICT_CHR22)
            excl_simw = bool(lo95 > UB_STRICT_SIMW)
            excl_obs25 = bool(lo95 > UB_OBS_RANGE)
            sig_gt_ils = bool(z_ils >= 1.96)
            row_info[str(f)] = dict(
                A30=round(m, 1), A30_se=round(se, 1),
                A22=round(d["expected_tracts_2p8Gb"]["A_2.2_ooa0"], 1),
                A30_05=round(d["expected_tracts_2p8Gb"]["A_3.0_ooa05"], 1),
                A50_d10=round(d["expected_tracts_2p8Gb"]["A_5.0_ooa05_div10"], 1),
                Bchr10=round(d["expected_tracts_2p8Gb"]["B_3.0_ooa0_chr10"], 1),
                z_vs_ils=round(z_ils, 2),
                sig_gt_ils=sig_gt_ils,
                excl_chr22_ub145=excl_chr22,
                excl_simw_ub=excl_simw,
                excl_obs25_ub60=excl_obs25,
            )
            tag = "*" if sig_gt_ils else " "
            tag2 = "!" if excl_chr22 else " "
            line += f"{100*f:4.2f}%:{m:5.1f}±{se:4.1f}{tag}{tag2} | "
        print(line)
        grid_summary[donor_tag][f"{tp}ka"] = row_info

# 4. Matched Table 2 Benchmarks Summary
print("\n=== 4. MATCHED TABLE 2 BENCHMARKS (Empirical HapMap II GRCh37 Map) ===")
t2_models = [
    ("Observed (Stage Z5 HT / chr22)", None),
    ("Empirical ILS (mu=1.25e-8, 650ka)", "EMP_ILS_base"),
    ("Empirical ILS (mu=1.50e-8, chr22-cal)", "EMP_ILS_mu1.5e-8"),
    ("Uniform ILS (0.52 cM/Mb, Z2 baseline)", "UNIF_ILS_0.52"),
    ("Empirical 0.25% DEN @ 100 ka", "EMP_MIX_DEN_f0.0025_t100ka"),
    ("Empirical 0.5% DEN @ 100 ka", "EMP_MIX_DEN_f0.005_t100ka"),
    ("Empirical 1% DEN @ 50-250 ka (range)", "RANGE_1PCT"),
    ("Empirical 1% DEN-sister @ 150 ka", "EMP_MIX_DENSIS_f0.01_t150ka"),
    ("Empirical 1% Basal Ghost @ 100-600 ka", "RANGE_BASAL_1PCT"),
]
for label, key in t2_models:
    if key is None:
        print(f"  {label:38s} | A2.2=0 (UB<=145) | A3.0=0 (UB<=145) | A3.0_05=18.9±18.4 | A5_d10=20.9±18.4 | Bchr10=23.9±18.4")
    elif key == "RANGE_1PCT":
        ms = [data[f"EMP_MIX_DEN_f0.01_t{t}ka"]["expected_tracts_2p8Gb"] for t in [50, 100, 150, 250]]
        def rng(k): return f"{min(x[k] for x in ms):.0f}-{max(x[k] for x in ms):.0f}"
        print(f"  {label:38s} | A2.2={rng('A_2.2_ooa0'):11s} | A3.0={rng('A_3.0_ooa0'):11s} | A3.0_05={rng('A_3.0_ooa05'):11s} | A5_d10={rng('A_5.0_ooa05_div10'):11s} | Bchr10={rng('B_3.0_ooa0_chr10'):11s}")
    elif key == "RANGE_BASAL_1PCT":
        ms = [data[f"EMP_MIX_BASAL_f0.01_t{t}ka"]["expected_tracts_2p8Gb"] for t in [100, 250, 400, 600]]
        def rng(k): return f"{min(x[k] for x in ms):.0f}-{max(x[k] for x in ms):.0f}"
        print(f"  {label:38s} | A2.2={rng('A_2.2_ooa0'):11s} | A3.0={rng('A_3.0_ooa0'):11s} | A3.0_05={rng('A_3.0_ooa05'):11s} | A5_d10={rng('A_5.0_ooa05_div10'):11s} | Bchr10={rng('B_3.0_ooa0_chr10'):11s}")
    else:
        et = data[key]["expected_tracts_2p8Gb"]
        print(f"  {label:38s} | A2.2={et['A_2.2_ooa0']:11.1f} | A3.0={et['A_3.0_ooa0']:11.1f} | A3.0_05={et['A_3.0_ooa05']:11.1f} | A5_d10={et['A_5.0_ooa05_div10']:11.1f} | Bchr10={et['B_3.0_ooa0_chr10']:11.1f}")

summary_out = dict(
    n_scenarios=len(data),
    k0_upper_bounds=dict(
        strata=ub_strata,
        chr22_unfiltered_poisson_95_ub=round(gw_chr22_pois, 1),
        chr22_unfiltered_binomial_95_ub=round(gw_chr22_binom, 1),
        stratified_S0_S3_worst_case_95_ub=ub_strata["S3_10_19"]["hypergeom_ub95"],
        stratified_S0_S4_worst_case_95_ub=ub_strata["S4_lt10"]["hypergeom_ub95"],
        stratified_S0_S4_plus_chr22_95_ub=ub_s4_plus_chr22,
        homogeneous_2449_windows_95_ub=round(gw_homog_2449, 1),
        sim_weighted_ils_q=q_ils,
        sim_weighted_ils_749_95_ub=ub_ils_749,
        sim_weighted_ils_plus_chr22_95_ub=ub_ils_pool,
        sim_weighted_mix1pct_q=q_mix,
        sim_weighted_mix1pct_749_95_ub=ub_mix_749,
        sim_weighted_mix1pct_plus_chr22_95_ub=ub_mix_pool,
    ),
    grid=grid_summary,
)
with open(OUT_JSON, "w") as f:
    json.dump(summary_out, f, indent=2)
print(f"\nSaved {OUT_JSON}")
