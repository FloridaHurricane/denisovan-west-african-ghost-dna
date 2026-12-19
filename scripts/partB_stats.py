#!/usr/bin/env python3
"""GD-76 Part B: two-waves correlation, group comparisons and modality checks on the 34 unbroken lengths. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
from scipy import stats
O = "/workspace/ghost-dna/catalog/traits_and_two_waves/"
rows = list(csv.DictReader(open(O + "two_waves_lengths_34.tsv"), delimiter="\t"))
def fl(x):
    try: return float(x)
    except: return np.nan
split = np.array([fl(r["split_den_apecal_Ma_all"]) for r in rows])
ape = np.array([fl(r["ape_checked_age_Ma"]) for r in rows])
kb = np.array([fl(r["length_kb"]) for r in rows])
cmd = np.array([fl(r["decode2019_cM"]) for r in rows]); cpy = np.array([fl(r["pyrhoYRI_cM"]) for r in rows])
agd = np.array([fl(r["length_age_years_decode"]) for r in rows]); agp = np.array([fl(r["length_age_years_pyrho"]) for r in rows])
sw = np.array([fl(r["sliding_window_length_kb"]) for r in rows])
pap = np.array([r["papuan_shared"] == "True" for r in rows])
names = [r["id"][16:] for r in rows]
cmd_ok = cmd > 0; agd_ok = np.isfinite(agd)
res = dict(n=len(rows), decode_map_missing=[names[i] for i in range(len(rows)) if not cmd_ok[i]])
def sp(x, y, mask=None):
    m = np.isfinite(x) & np.isfinite(y) & (x > 0) & (y > 0)
    if mask is not None: m &= mask
    rho, p = stats.spearmanr(x[m], y[m]); pr, pp = stats.pearsonr(np.log(x[m]), np.log(y[m]))
    return dict(n=int(m.sum()), spearman_rho=round(float(rho), 3), spearman_p=round(float(p), 4),
                pearson_loglog_r=round(float(pr), 3), pearson_loglog_p=round(float(pp), 4))
C = {}
for xn, x in (("split_age", split), ("ape_checked_age", ape)):
    for yn, y, mk in (("length_kb", kb, None), ("decode_cM", cmd, cmd_ok), ("pyrho_cM", cpy, None),
                      ("length_age_decode", agd, agd_ok), ("length_age_pyrho", agp, None), ("sliding_window_kb", sw, None)):
        C["%s_vs_%s" % (xn, yn)] = sp(x, y, mk)
res["correlations"] = C
# partial: split vs length controlling for local recombination rate? Spearman partial via ranks
def partial_spearman(x, y, z):
    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
    rx, ry, rz = [stats.rankdata(v[m]) for v in (x, y, z)]
    def resid(a, b):
        b1 = np.c_[np.ones(len(b)), b]; return a - b1 @ np.linalg.lstsq(b1, a, rcond=None)[0]
    r, p = stats.pearsonr(resid(rx, rz), resid(ry, rz)); return dict(n=int(m.sum()), partial_rho=round(float(r), 3), p=round(float(p), 4))
def mw(a, b):
    a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2: return dict(n_a=int(len(a)), n_b=int(len(b)))
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    return dict(n_a=int(len(a)), n_b=int(len(b)), median_a=round(float(np.median(a)), 4), median_b=round(float(np.median(b)), 4), mannwhitney_p=round(float(p), 4))
G = {}
young = split < 0.8; old = split > 1.2
for yn, y in (("length_kb", kb), ("decode_cM", np.where(cmd_ok, cmd, np.nan)), ("pyrho_cM", cpy), ("length_age_pyrho", agp), ("length_age_decode", agd), ("sliding_window_kb", sw)):
    G["split_lt_0.8Ma_vs_gt_1.2Ma__" + yn] = mw(y[young], y[old])
    G["papuan_shared_vs_africa_only__" + yn] = mw(y[pap], y[~pap])
res["group_tests"] = G
res["split_lt_0.8Ma_list"] = [names[i] for i in range(len(rows)) if young[i]]
res["split_gt_1.2Ma_list_n"] = int(old.sum())
res["young_split_stretches"] = [dict(name=names[i], split_Ma=float(split[i]), length_kb=float(kb[i]), decode_cM=None if not cmd_ok[i] else float(cmd[i]),
    pyrho_cM=float(cpy[i]), length_age_pyrho_years=float(agp[i]), length_age_decode_years=None if not agd_ok[i] else float(agd[i]),
    rank_pyrho_cM_from_smallest=int((cpy < cpy[i]).sum() + 1), rank_kb_from_smallest=int((kb < kb[i]).sum() + 1)) for i in range(len(rows)) if names[i] in ("chr13_105866000", "chr17_4586000")]
res["papuan_shared_list"] = [names[i] for i in range(len(rows)) if pap[i]]

# ---- modality ----
def gmm1d(x, k, iters=500):
    x = np.asarray(x, float); n = len(x)
    best = None
    rng = np.random.default_rng(1)
    for init in range(5):
        if k == 1: mu = np.array([x.mean()]); sd = np.array([x.std() + 1e-6]); w = np.array([1.0])
        else:
            qs = np.quantile(x, np.linspace(0.1, 0.9, k)) + (rng.normal(0, 0.05, k) if init else 0)
            mu = qs; sd = np.full(k, x.std() + 1e-6); w = np.full(k, 1.0 / k)
        ll_old = -np.inf
        for _ in range(iters):
            lp = np.log(w + 1e-300)[None, :] + stats.norm.logpdf(x[:, None], mu[None, :], sd[None, :])
            mx = lp.max(1); lse = mx + np.log(np.exp(lp - mx[:, None]).sum(1)); ll = lse.sum()
            gam = np.exp(lp - lse[:, None])
            Nk = gam.sum(0) + 1e-12
            w = Nk / n; mu = (gam * x[:, None]).sum(0) / Nk
            sd = np.sqrt((gam * (x[:, None] - mu[None, :]) ** 2).sum(0) / Nk + 1e-6)
            if abs(ll - ll_old) < 1e-9: break
            ll_old = ll
        if best is None or ll > best[0]: best = (ll, w.copy(), mu.copy(), sd.copy())
    ll, w, mu, sd = best
    nparam = 3 * k - 1
    return dict(loglik=float(ll), bic=float(-2 * ll + nparam * np.log(n)), aic=float(-2 * ll + 2 * nparam),
                weights=[round(float(v), 3) for v in w], means=[round(float(v), 3) for v in mu], sds=[round(float(v), 3) for v in sd])
def dip(x):
    """Hartigan & Hartigan (1985) dip statistic."""
    x = np.sort(np.asarray(x, float)); n = len(x)
    # algorithm following the description in Hartigan 1985 / Wikipedia pseudocode
    low, high = 0, n - 1; dip_ = 0.0
    gcm = [0] * n; lcm = [0] * n
    # compute GCM and LCM globally first via monotone convex hull approach
    def gcm_lr(x):
        st = [0]
        for i in range(1, n):
            st.append(i)
            while len(st) >= 3:
                a, b, c = st[-3], st[-2], st[-1]
                if (x[b] - x[a]) * (c - b) >= (x[c] - x[b]) * (b - a) and x[b] != x[a] or (x[b] - x[a]) * (c - b) > (x[c] - x[b]) * (b - a):
                    st.pop(-2)
                else: break
        return st
    return None
MOD = {}
for yn, y in (("length_kb", kb), ("pyrho_cM", cpy), ("decode_cM", cmd[cmd_ok]), ("length_age_pyrho", agp), ("sliding_window_kb", sw)):
    lx = np.log(y[np.isfinite(y) & (y > 0)])
    g1 = gmm1d(lx, 1); g2 = gmm1d(lx, 2)
    MOD[yn] = dict(n=len(lx), gmm1=g1, gmm2=g2, delta_bic_1_minus_2=round(g1["bic"] - g2["bic"], 2),
                   shapiro_log_p=round(float(stats.shapiro(lx).pvalue), 4),
                   note="delta BIC > 0 favours 2 components; > 6 is strong evidence")
res["modality"] = MOD
# distribution summary
for yn, y in (("length_kb", kb), ("pyrho_cM", cpy), ("decode_cM", cmd[cmd_ok]), ("length_age_pyrho_years", agp), ("length_age_decode_years", agd[agd_ok]), ("sliding_window_kb", sw)):
    y = y[np.isfinite(y)]
    res.setdefault("distributions", {})[yn] = dict(n=len(y), min=round(float(y.min()), 4), q25=round(float(np.quantile(y, .25)), 4),
        median=round(float(np.median(y)), 4), q75=round(float(np.quantile(y, .75)), 4), max=round(float(y.max()), 4))
json.dump(res, open(O + "scratch/two_waves_stats.json", "w"), indent=1)
print(json.dumps(res, indent=1))
