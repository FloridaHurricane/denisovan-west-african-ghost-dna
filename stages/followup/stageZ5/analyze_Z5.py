import json, math, numpy as np
from collections import defaultdict

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
plan_data = json.load(open(Z5 + "results/stratified_plan.json"))
totals = plan_data["strata_totals"]
# deduplicate evals
ev = {}
for l in open(Z5 + "results/candidates_eval.jsonl"):
    if l.strip():
        d = json.loads(l)
        ev[d["id"]] = d

by_s = defaultdict(list)
for d in ev.values():
    by_s[d["stratum"]].append(d)

STRATA = ["S0_ge50", "S1_40_49", "S2_20_39", "S3_10_19", "S4_lt10"]

def ht_estimate(pred):
    est = 0.0
    var = 0.0
    detail = {}
    for s in STRATA:
        N = totals[s]
        items = by_s[s]
        n = len(items)
        k = sum(1 for x in items if "skip" not in x and pred(x))
        p = k / n if n > 0 else 0.0
        est_s = N * p
        # finite-population corrected variance of N * p
        fpc = (N - n) / (N - 1) if N > 1 else 0.0
        var_s = (N ** 2) * fpc * (p * (1 - p) / max(n - 1, 1)) if n > 1 else 0.0
        est += est_s
        var += var_s
        detail[s] = {"N": N, "n": n, "k": k, "est": round(est_s, 1)}
    se = math.sqrt(var)
    return est, se, detail

print("=== STRATIFIED GENOME-WIDE COUNTS (ALL 22 AUTOSOMES, 752 EVALUATED WINDOWS) ===")
configs = [
    ("Metric A (Full callable, Stage Z2 exact): <=2.2/10kb, OOA==0%",   lambda x: x["A_fafr_2.2"] >= 0.10 and x["A_fooa_2.2"] == 0.0),
    ("Metric A (Full callable, Stage Z2 exact): <=3.0/10kb, OOA==0%",   lambda x: x["A_fafr_3.0"] >= 0.10 and x["A_fooa_3.0"] == 0.0),
    ("Metric A (Full callable, Stage Z2 exact): <=3.0/10kb, OOA<=0.5%", lambda x: x["A_fafr_3.0"] >= 0.10 and x["A_fooa_3.0"] <= 0.005),
    ("Metric A (Full callable, Stage Z2 exact): <=5.0/10kb, OOA==0%",   lambda x: x["A_fafr_5.0"] >= 0.10 and x["A_fooa_5.0"] == 0.0),
    ("Metric A (Full callable, Stage Z2 exact): <=5.0/10kb, OOA<=0.5%", lambda x: x["A_fafr_5.0"] >= 0.10 and x["A_fooa_5.0"] <= 0.005),
    ("Metric A DIVERGENT (med_afr>=10): <=3.0/10kb, OOA==0%",           lambda x: x["A_fafr_3.0"] >= 0.10 and x["A_fooa_3.0"] == 0.0 and x["A_med_afr"] >= 10.0),
    ("Metric A DIVERGENT (med_afr>=10): <=5.0/10kb, OOA==0%",           lambda x: x["A_fafr_5.0"] >= 0.10 and x["A_fooa_5.0"] == 0.0 and x["A_med_afr"] >= 10.0),
    ("Metric A DIVERGENT (med_afr>=10): <=5.0/10kb, OOA<=0.5%",         lambda x: x["A_fafr_5.0"] >= 0.10 and x["A_fooa_5.0"] <= 0.005 and x["A_med_afr"] >= 10.0),
    ("Metric B (1000G-poly only, Stage T): <=2.2/10kb, OOA==0%",        lambda x: x["B_fafr_2.2"] >= 0.10 and x["B_fooa_2.2"] == 0.0),
    ("Metric B (1000G-poly only, Stage T): <=3.0/10kb, OOA==0%",        lambda x: x["B_fafr_3.0"] >= 0.10 and x["B_fooa_3.0"] == 0.0),
    ("Metric B (1000G-poly only, Stage T): <=3.0/10kb, OOA<=0.5%",      lambda x: x["B_fafr_3.0"] >= 0.10 and x["B_fooa_3.0"] <= 0.005),
    ("Metric B DIVERGENT (med_afr>=8): <=3.0/10kb, OOA==0%",            lambda x: x["B_fafr_3.0"] >= 0.10 and x["B_fooa_3.0"] == 0.0 and x["B_med_afr"] >= 8.0),
    ("Metric B DIVERGENT (med_afr>=8): <=3.0/10kb, OOA<=0.5%",          lambda x: x["B_fafr_3.0"] >= 0.10 and x["B_fooa_3.0"] <= 0.005 and x["B_med_afr"] >= 8.0),
    ("Metric B CHR10-LIKE (med_afr>=10, bimod gap): <=3.0, OOA==0%",    lambda x: x["B_fafr_3.0"] >= 0.10 and x["B_fooa_3.0"] == 0.0 and x["B_med_afr"] >= 10.0 and x["B_bimodal"][1] <= 30),
]

summary = {}
for label, pred in configs:
    est, se, det = ht_estimate(pred)
    obs_tot = sum(det[s]["k"] for s in STRATA)
    s_str = " | ".join(f"{s}:{det[s]['k']}/{det[s]['n']}" for s in STRATA)
    print(f"{label:<64} -> GW est = {est:6.1f} +/- {se:5.1f}  (obs={obs_tot:3d}: {s_str})")
    summary[label] = {"gw_est": round(est, 1), "se": round(se, 1), "obs": obs_tot, "strata": det}

# List all surviving Metric A hits (<=5.0, OOA<=0.5%) and Metric A <=3.0 hits!
hits_A3 = [x for s in STRATA for x in by_s[s] if "skip" not in x and x["A_fafr_3.0"] >= 0.10 and x["A_fooa_3.0"] <= 0.005]
hits_A5_0 = [x for s in STRATA for x in by_s[s] if "skip" not in x and x["A_fafr_5.0"] >= 0.10 and x["A_fooa_5.0"] == 0.0]
hits_B3_div = [x for s in STRATA for x in by_s[s] if "skip" not in x and x["B_fafr_3.0"] >= 0.10 and x["B_fooa_3.0"] == 0.0 and x["B_med_afr"] >= 8.0]

print(f"\n=== ALL METRIC A HITS (<=3.0/10kb, OOA<=0.5%): {len(hits_A3)} ===")
for h in hits_A3:
    print(f"  {h['id']:<26} call={h['call_bp']:5d} afr10={h['afr10_ooa0']:3d} A3:AFR={h['A_fafr_3.0']:.3f} OOA={h['A_fooa_3.0']:.5f} p10={h['A_p10_afr']:4.1f} med={h['A_med_afr']:4.1f} minOOA={h['A_min_ooa']:4.1f}")

print(f"\n=== ALL METRIC A HITS (<=5.0/10kb, OOA==0%): {len(hits_A5_0)} ===")
for h in hits_A5_0:
    print(f"  {h['id']:<26} call={h['call_bp']:5d} afr10={h['afr10_ooa0']:3d} A5:AFR={h['A_fafr_5.0']:.3f} OOA={h['A_fooa_5.0']:.5f} p10={h['A_p10_afr']:4.1f} med={h['A_med_afr']:4.1f} minOOA={h['A_min_ooa']:4.1f}")

print(f"\n=== ALL METRIC B DIVERGENT HITS (med>=8, <=3.0/10kb, OOA==0%): {len(hits_B3_div)} ===")
for h in sorted(hits_B3_div, key=lambda x: x["A_p10_afr"])[:25]:
    print(f"  {h['id']:<26} call={h['call_bp']:5d} afr10={h['afr10_ooa0']:3d} B3:AFR={h['B_fafr_3.0']:.3f} p10B={h['B_p10_afr']:4.1f} medB={h['B_med_afr']:4.1f} | p10A={h['A_p10_afr']:4.1f} medA={h['A_med_afr']:4.1f} bimod={h['B_bimodal']}")

# Also chr22 independent extrapolation (28.9 Mb evaluated out of ~2,600 Mb callable autosomes -> factor ~90x)
c22 = json.load(open(Z5 + "results/chr22_full_verify.json"))
scale22 = 2600.0 / (c22["chr22_n_eval_34kb"] * 0.017)
print(f"\n=== CHR22 INDEPENDENT UNFILTERED EXTRAPOLATION (scale ~{scale22:.1f}x) ===")
for k, v in c22["metricA_full"].items():
    print(f"  chr22 Metric A {k}: {v} windows (gw ~ {v*scale22:.0f}, or {v*scale22/2:.0f} non-overlapping loci)")
for k, v in c22["metricB_poly"].items():
    print(f"  chr22 Metric B {k}: {v} windows (gw ~ {v*scale22:.0f}, or {v*scale22/2:.0f} non-overlapping loci)")

json.dump({"summary": summary, "hits_A3": hits_A3, "hits_A5_0": hits_A5_0, "hits_B3_div": hits_B3_div},
          open(Z5 + "results/stageZ5_prelim_summary.json", "w"), indent=2)
