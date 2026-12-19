# Stage H3 analysis: tract depth = d_max and pi (YRI 212 haplotypes, gnomAD HGDP+1KG v2) normalised by local human-chimp divergence
# (UCSC hg19/panTro4 axtNet), and whether the H1 gap pattern tracks it. UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, gzip, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); from hlib import *
Hd = "/workspace/ghost-dna/followup/stageH/"
T = np.load(Hd + "results/stageH2_tracks_bins.npz"); Gc = np.load(Hd + "results/stageH2_gc_cpg_bins.npz"); CH_ = np.load(Hd + "results/stageH3_chimp_bins.npz")
REC, BV, ACC, GC, CPG = T["REC"], T["B"], T["ACC"], Gc["GC"], Gc["CPG"]; AL, MM = CH_["aligned"].astype(float), CH_["mismatch"].astype(float)
Z = np.load(Hd + "scratch/yri_hap_all.npz"); NH = 212
# ---- hg38 -> hg19 using inverted hg19->hg38 chain blocks
bl = {}; cur = None
with gzip.open(Hd + "scratch/hg19ToHg38.over.chain.gz", "rt") as f:
    for line in f:
        t = line.split()
        if not t: continue
        if t[0] == "chain": cur = (t[2], t[7], t[9]); tp, qp = int(t[5]), int(t[10]); continue
        sz = int(t[0])
        if cur[2] == "+" and cur[0] == cur[1]: bl.setdefault(cur[0], []).append((qp, tp, sz))
        if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
bl = {k: np.array(sorted(v)) for k, v in bl.items()}
pos19 = np.full(len(Z["pos38"]), -1, np.int64)
for c in np.unique(Z["chrom"]):
    m = Z["chrom"] == c; b = bl["chr" + str(c)]; p0 = Z["pos38"][m] - 1; i = np.searchsorted(b[:, 0], p0, "right") - 1; ii = np.maximum(i, 0)
    ok = (i >= 0) & (p0 < b[ii, 0] + b[ii, 2]); pos19[m] = np.where(ok, b[ii, 1] + (p0 - b[ii, 0]) + 1, -1)
sb = site_bin(Z["piece"], pos19); ok = (pos19 > 0) & (sb >= 0)
key = Z["piece"].astype(np.int64)[ok] * 10**10 + pos19[ok]; o = np.argsort(key); key = key[o]; HAP = np.unpackbits(Z["hap"][ok][o], axis=1)[:, :NH].astype(np.float32)
print("sites", len(key), "of", len(pos19), flush=True)
def window_stats(ii):
    ii = np.asarray(ii); pc = int(piece[ii[0]]); lo = pc * 10**10 + int(bst[ii[0]]) + 1; hi = pc * 10**10 + int(bst[ii[-1]]) + 1000
    a, b = np.searchsorted(key, lo, "left"), np.searchsorted(key, hi, "right"); L = len(ii) * 1000.0
    call = np.nansum(ACC[ii]) * 1000.0; al = AL[ii].sum(); mm = MM[ii].sum()
    if b - a < 2 or al < 0.3 * L or call < 0.3 * L: return np.array([np.nan] * 4)
    X = HAP[a:b].T; Dm = X @ (1 - X).T; Dm = Dm + Dm.T; dmax = Dm.max(); pi = Dm.sum() / (NH * (NH - 1)); div = mm / al
    return np.array([dmax / call, pi / call, dmax / call / div, pi / call / div])   # d_max rate, pi rate, d_max/div, pi/div
NAMES = ["dmax_rate", "pi_rate", "dmax_over_div", "pi_over_div"]
def cov_new(ii): return np.array([np.log(np.nanmean(REC[ii]) + 0.01), np.nanmean(BV[ii]), np.nanmean(ACC[ii]), np.nanmean(GC[ii]), np.nanmean(CPG[ii]) * 100, vc[ii].sum() / (len(ii) * 1000.0)])
def cov_full(ii): return np.r_[base_cov(ii), cov_new(ii)[:5]]
nu = len(U); sub = make_sub(); C = B["csfs_proj100"].astype(float); out = {}
ctrl = match(sub, cov_full)
ws = np.array([window_stats(s["ii"]) for s in sub]); wc = np.array([[window_stats(c[k * len(s["ii"]):(k + 1) * len(s["ii"])]) for k in range(10)] for s, c in zip(sub, ctrl)])   # (nsub, 10, 4)
print("window stats done; NaN S", int(np.isnan(ws[:, 0]).sum()), "of", len(sub), flush=True)
w_ = np.array([len(s["ii"]) for s in sub], float)
def unit_depth():
    S_ = np.full((nu, 4), np.nan); C_ = np.full((nu, 4), np.nan)
    for ui in range(nu):
        m = np.array([s["u"] == ui for s in sub]) if False else None
    return S_, C_
us = np.array([s["u"] for s in sub]); S_ = np.full((nu, 4), np.nan); C_ = np.full((nu, 4), np.nan)
cm = np.nanmedian(wc, 1)
for ui in range(nu):
    m = (us == ui) & np.isfinite(ws[:, 0]) & np.isfinite(cm[:, 0])
    if m.any(): S_[ui] = np.average(ws[m], axis=0, weights=w_[m]); C_[ui] = np.average(cm[m], axis=0, weights=w_[m])
okU = np.isfinite(S_[:, 0]); out["n_units_with_depth"] = int(okU.sum())
rng = np.random.default_rng(5); BI = rng.integers(0, okU.sum(), (2000, okU.sum())); iu = np.nonzero(okU)[0]
out["S_vs_ctrl_depth"] = {}
for j, nm in enumerate(NAMES):
    d = np.log(S_[iu, j] / C_[iu, j]); bb = np.array([np.mean(d[b]) for b in BI]); out["S_vs_ctrl_depth"][nm] = dict(S_median=float(np.median(S_[iu, j])), ctrl_median=float(np.median(C_[iu, j])), mean_log_ratio=float(d.mean()), ratio=float(np.exp(d.mean())), ci=np.exp(np.percentile(bb, [2.5, 97.5])).round(3).tolist(), frac_units_S_deeper=float((d > 0).mean()))
US, UC = unit_tables(sub, ctrl, C, nu)
g, ci, _ = gap_boot(US, UC); out["gap_H2_full_controls"] = dict(gap=round(g, 3), ci=np.round(ci, 3).tolist())
out["strata"] = {}
for j, nm in enumerate(NAMES):
    for basis, v in (("S_depth", S_[:, j]), ("S_minus_ctrl_log", np.log(S_[:, j] / C_[:, j]))):
        q1, q2 = np.nanpercentile(v[iu], [100 / 3, 200 / 3])
        for lab, m in (("low", v <= q1), ("mid", (v > q1) & (v <= q2)), ("high", v > q2)):
            idx = np.nonzero(m & okU)[0]; g, ci, _ = gap_boot(US, UC, idx=idx); out["strata"]["%s|%s|%s" % (nm, basis, lab)] = dict(n=int(len(idx)), gap=round(g, 3), ci=np.round(ci, 3).tolist(), cut=[round(float(q1), 5), round(float(q2), 5)])
# ---- rematch also on normalised depth (pi_over_div, dmax_over_div); candidate pool reduced to 600 windows per length for speed
def cov_depth(ii):
    s = window_stats(ii); return np.r_[cov_full(ii), np.log(s[2:4])]
ctrl2 = match(sub, cov_depth, ncand=600); US2, UC2 = unit_tables(sub, ctrl2, C, nu)
g, ci, bb = gap_boot(US2, UC2); out["gap_rematched_incl_norm_depth"] = dict(gap=round(g, 3), ci=np.round(ci, 3).tolist(), p_two_sided=round(float(2 * min((bb >= 0).mean(), (bb <= 0).mean())), 4))
ctrl3 = match(sub, cov_full, ncand=600); US3, UC3 = unit_tables(sub, ctrl3, C, nu); g, ci, _ = gap_boot(US3, UC3); out["gap_H2_full_ncand600_reference"] = dict(gap=round(g, 3), ci=np.round(ci, 3).tolist())
wc2 = np.array([[window_stats(c[k * len(s["ii"]):(k + 1) * len(s["ii"])]) for k in range(10)] for s, c in zip(sub, ctrl2)]); cm2 = np.nanmedian(wc2, 1); C2_ = np.full((nu, 4), np.nan)
for ui in range(nu):
    m = (us == ui) & np.isfinite(ws[:, 0]) & np.isfinite(cm2[:, 0])
    if m.any(): C2_[ui] = np.average(cm2[m], axis=0, weights=w_[m])
out["depth_balance_after_depth_rematch"] = {nm: dict(S=float(np.nanmedian(S_[:, j])), ctrl=float(np.nanmedian(C2_[:, j]))) for j, nm in enumerate(NAMES)}
# ---- correlation: per-unit deficit vs depth
MID, HI = masks(100); y = (US[:, HI].mean(1) / np.maximum(US[:, MID].mean(1), 1e-9)) - (UC[:, HI].mean(1) / np.maximum(UC[:, MID].mean(1), 1e-9)); wgt = US[:, MID].mean(1)
from scipy.stats import spearmanr
out["spearman_deficit_vs_depth"] = {}
for j, nm in enumerate(NAMES):
    x = np.log(S_[iu, j] / C_[iu, j]); r_, p_ = spearmanr(x, y[iu]); out["spearman_deficit_vs_depth"][nm + "_S_minus_ctrl"] = dict(rho=round(float(r_), 3), p=round(float(p_), 4))
    x = S_[iu, j]; r_, p_ = spearmanr(x, y[iu]); out["spearman_deficit_vs_depth"][nm + "_S_depth"] = dict(rho=round(float(r_), 3), p=round(float(p_), 4))
json.dump(out, open(Hd + "results/stageH3.json", "w"), indent=1, default=float)
np.savez_compressed(Hd + "results/stageH3_unit_depth.npz", S_=S_, C_=C_, C2_=C2_)
for k, v in out.items():
    if k == "strata":
        for kk, vv in v.items(): print(kk, vv["n"], vv["gap"], vv["ci"])
    else: print(k, json.dumps(v)[:1500])
