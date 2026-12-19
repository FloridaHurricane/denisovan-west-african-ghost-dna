# Stage A Step 2 (observed): TRACE ghost tract lengths across populations. UNTESTED HYPOTHESIS work.
# Data: Zhang et al. 2026 TRACE tables (doi:10.1126/science.aef8874; Zenodo 10.5281/zenodo.19685110, CC-BY-4.0),
# locally filtered copy in ../../overlap/trace_filtered/ (bp lengths only: length(cM), t1s/t2s were NOT kept locally).
import pandas as pd, numpy as np, json, os
D = "/workspace/ghost-dna/overlap/trace_filtered/"; OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)
pops = {"YRI": "wafr", "LWK": "eafr", "EUR": "eur", "EAS": "eas", "SAS": "sas", "OCN": "ocn"}
grp = {"YRI": "WestAfrica", "LWK": "OtherAfrica", "EUR": "NonAfrica", "EAS": "NonAfrica", "SAS": "NonAfrica", "OCN": "NonAfrica"}
MIN = 50000; B = 1000; rng = np.random.default_rng(11)
T = {}
for p, k in pops.items():
    t = pd.read_csv(D + "trace_t15000_%s.tsv.gz" % k, sep="\t")
    t["ind"] = t.samplename.str.replace(r"\.hap\d$", "", regex=True); t["pop"] = p
    T[p] = t
A = pd.concat(T.values(), ignore_index=True); A["L"] = A["length(bp)"].astype(float)
def excess(x, thr=MIN): x = x[x >= thr]; return float((x - thr).mean()) if len(x) else np.nan
def boot(df, f, n=500):
    inds = df.ind.unique(); g = {i: v.L.values for i, v in df.groupby("ind")}
    vals = []
    for _ in range(n):
        s = rng.choice(inds, len(inds)); vals.append(f(np.concatenate([g[i] for i in s])))
    return np.percentile(vals, [2.5, 97.5]).tolist(), np.array(vals)
res = {"per_pop": {}, "thresholds": {}, "notes": []}
bootv = {}
for p in pops:
    for lab in ("Ghost", "NEA"):
        df = A[(A["pop"] == p) & (A.assign_label == lab)]
        if len(df) < 200: continue
        ci, bv = boot(df, excess); bootv[(p, lab)] = bv
        res["per_pop"]["%s|%s" % (p, lab)] = dict(n=len(df), haps=int(df.samplename.nunique()), mean_len=round(df.L.mean()), median=float(df.L.median()),
            excess_kb=round(excess(df.L.values) / 1e3, 2), excess_ci_kb=[round(c / 1e3, 2) for c in ci],
            frac_gt200kb=round(float((df.L > 2e5).mean()), 4), frac_gt300kb=round(float((df.L > 3e5).mean()), 5),
            mean_posterior=round(float(df.mean_posterior.mean()), 3))
        res["thresholds"]["%s|%s" % (p, lab)] = {str(th // 1000): round(excess(df.L.values, th) / 1e3, 2) for th in (50000, 60000, 75000, 100000, 150000)}
# pooled non-Africa ghost, and ratios with bootstrap
nonafr = A[(A["pop"].isin(["EUR", "EAS", "SAS", "OCN"])) & (A.assign_label == "Ghost")]
ci, bnon = boot(nonafr, excess); en = excess(nonafr.L.values)
res["nonAfr_ghost_excess_kb"] = [round(en / 1e3, 2), [round(c / 1e3, 2) for c in ci]]
nonafr3 = A[(A["pop"].isin(["EUR", "EAS", "SAS"])) & (A.assign_label == "Ghost")]
for p in ("YRI", "LWK"):
    r = bootv[(p, "Ghost")] / bnon
    res["ratio_%s_vs_nonAfr" % p] = dict(ratio=round(excess(A[(A["pop"] == p) & (A.assign_label == "Ghost")].L.values) / en, 3),
                                          ci95=np.percentile(r, [2.5, 97.5]).round(3).tolist(), p_le1=float((r <= 1).mean()))
# Neanderthal calibrator: NEA tracts in EUR/EAS/SAS (single pulse ~47 ka) vs ghost tracts in the same populations
nea = A[(A["pop"].isin(["EUR", "EAS", "SAS"])) & (A.assign_label == "NEA")]
_, bnea = boot(nea, excess); _, bg3 = boot(nonafr3, excess)
rr = bnea / bg3
res["NEA_over_ghost_excess_nonAfr"] = dict(ratio=round(excess(nea.L.values) / excess(nonafr3.L.values), 3), ci95=np.percentile(rr, [2.5, 97.5]).round(3).tolist())
# matched loci: YRI ghost tracts that overlap any non-African ghost tract vs YRI ghost tracts absent outside Africa
chroms = ["chr%d" % i for i in range(1, 23)]
def binmask(df):
    m = {}
    for c, g in df.groupby("chromosome"):
        n = int(g.end.max() // B) + 2; a = np.zeros(n + 1, np.int32)
        np.add.at(a, (g.start.values // B).astype(int), 1); np.add.at(a, (g.end.values // B).astype(int), -1)
        m[c] = np.cumsum(a)[:n] > 0
    return m
mN = binmask(nonafr); mL = binmask(A[(A["pop"] == "LWK") & (A.assign_label == "Ghost")])
def ov(row, m):
    a = m.get(row.chromosome); 
    if a is None: return False
    s, e = int(row.start // B), int(row.end // B)
    return bool(a[s:min(e, len(a))].any())
y = A[(A["pop"] == "YRI") & (A.assign_label == "Ghost")].copy()
y["in_nonAfr"] = [ov(r, mN) for r in y.itertuples()]
y["in_LWK"] = [ov(r, mL) for r in y.itertuples()]
cls = {"YRI_tracts_at_nonAfr_ghost_loci": y[y.in_nonAfr], "YRI_tracts_absent_outside_Africa": y[~y.in_nonAfr],
       "YRI_tracts_absent_outside_YRI": y[~y.in_nonAfr & ~y.in_LWK]}
res["YRI_by_locus_class"] = {}
cb = {}
for k, df in cls.items():
    ci, bv = boot(df, excess, 300); cb[k] = bv
    res["YRI_by_locus_class"][k] = dict(n=len(df), excess_kb=round(excess(df.L.values) / 1e3, 2), ci95=[round(c / 1e3, 2) for c in ci],
                                         frac_gt200kb=round(float((df.L > 2e5).mean()), 4))
# matched: non-African ghost tracts at loci also carrying YRI ghost
mY = binmask(y)
nn = nonafr.copy(); nn["in_YRI"] = [ov(r, mY) for r in nn.itertuples()]
for k, df in {"nonAfr_tracts_at_YRI_ghost_loci": nn[nn.in_YRI], "nonAfr_tracts_not_in_YRI": nn[~nn.in_YRI]}.items():
    ci, bv = boot(df, excess, 300); cb[k] = bv
    res["YRI_by_locus_class"][k] = dict(n=len(df), excess_kb=round(excess(df.L.values) / 1e3, 2), ci95=[round(c / 1e3, 2) for c in ci],
                                         frac_gt200kb=round(float((df.L > 2e5).mean()), 4))
r = cb["YRI_tracts_at_nonAfr_ghost_loci"] / cb["nonAfr_tracts_at_YRI_ghost_loci"]
res["matched_locus_ratio_YRI_vs_nonAfr"] = dict(ratio=round(res["YRI_by_locus_class"]["YRI_tracts_at_nonAfr_ghost_loci"]["excess_kb"] / res["YRI_by_locus_class"]["nonAfr_tracts_at_YRI_ghost_loci"]["excess_kb"], 3), ci95=np.percentile(r, [2.5, 97.5]).round(3).tolist())
r2 = cb["YRI_tracts_absent_outside_YRI"] / cb["YRI_tracts_at_nonAfr_ghost_loci"]
res["YRIonly_vs_shared_within_YRI"] = dict(ratio=round(res["YRI_by_locus_class"]["YRI_tracts_absent_outside_YRI"]["excess_kb"] / res["YRI_by_locus_class"]["YRI_tracts_at_nonAfr_ghost_loci"]["excess_kb"], 3), ci95=np.percentile(r2, [2.5, 97.5]).round(3).tolist())
# two-component test in YRI: excess lengths ~ (1-w) Exp(mean m0 fixed to non-African) + w Exp(mean m1), LRT vs w = 0
from scipy import optimize, stats
x = y.L.values - MIN; m0 = en
def nll(th):
    w = 1 / (1 + np.exp(-th[0])); m1 = np.exp(th[1])
    return -np.sum(np.log((1 - w) * np.exp(-x / m0) / m0 + w * np.exp(-x / m1) / m1))
best = min((optimize.minimize(nll, [a, np.log(b)], method="Nelder-Mead") for a in (-3, -1, 0) for b in (4e4, 8e4, 1.5e5)), key=lambda o: o.fun)
nll0 = -np.sum(np.log(np.exp(-x / m0) / m0))
w = 1 / (1 + np.exp(-best.x[0])); m1 = np.exp(best.x[1])
# free single exponential in YRI for comparison
res["YRI_mixture"] = dict(m0_fixed_kb=round(m0 / 1e3, 2), w=round(float(w), 3), m1_kb=round(float(m1) / 1e3, 2), LRT=round(float(2 * (nll0 - best.fun)), 1),
                          note="m0 fixed to the pooled non-African ghost excess; LRT is not calibrated for caller bias")
# exponential-fit diagnostics: KS of excess vs exponential per population
for p in pops:
    xx = A[(A["pop"] == p) & (A.assign_label == "Ghost")].L.values - MIN
    res["per_pop"]["%s|Ghost" % p]["KS_vs_exp_D"] = round(float(stats.kstest(xx / xx.mean(), "expon").statistic), 4)
json.dump(res, open(os.path.join(OUT, "step2_observed.json"), "w"), indent=1)
# save length arrays for plotting
np.savez_compressed(os.path.join(OUT, "step2_lengths.npz"), **{"%s_%s" % (p, lab): A[(A["pop"] == p) & (A.assign_label == lab)].L.values for p in pops for lab in ("Ghost", "NEA")},
                    **{k: v.L.values for k, v in cls.items()})
print(json.dumps(res, indent=1))
