# Stage H2: rematch controls on recombination, B, accessibility, GC, CpG and Vindija coverage; regression of the gap on covariates
# with block-bootstrap CIs. UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); from hlib import *
Hd = "/workspace/ghost-dna/followup/stageH/"
T = np.load(Hd + "results/stageH2_tracks_bins.npz"); Gc = np.load(Hd + "results/stageH2_gc_cpg_bins.npz"); S1 = np.load(Hd + "results/stageH_1kg_sites.npz")
REC, BV, ACC, GC, CPG = T["REC"], T["B"], T["ACC"], Gc["GC"], Gc["CPG"]
sb = site_bin(S1["piece"], S1["pos"]); ok = (sb >= 0) & (S1["afr"] > 0) & (S1["afr"] < 1322); p = S1["afr"] / 1322.0
PI = np.bincount(sb[ok], weights=(2 * p * (1 - p))[ok], minlength=nbin)
def nm(a, ii): v = a[ii]; return np.nanmean(v) if np.isfinite(v).any() else np.nan
def cov_new(ii): return np.array([np.log(nm(REC, ii) + 0.01), nm(BV, ii), nm(ACC, ii), nm(GC, ii), nm(CPG, ii) * 100, vc[ii].sum() / (len(ii) * 1000.0)])
def cov_full(ii): return np.r_[base_cov(ii), cov_new(ii)[:5]]
def cov_pi(ii): return np.r_[cov_full(ii), PI[ii].sum() / (len(ii) * 1000.0) * 1e3]
NAMES = ["log_recomb_cM_Mb", "B", "accessible_frac", "GC", "CpG_per_100bp", "vindija_called_per_bp"]
nu = len(U); sub = make_sub(); C = B["csfs_proj100"].astype(float); out = {"tiers": {}}
def balance(ctrl):
    cs = np.array([cov_new(s["ii"]) for s in sub]); cc = np.array([cov_new(c) for c in ctrl]); pis = np.array([PI[s["ii"]].sum() / len(s["ii"]) for s in sub]); pic = np.array([PI[c].sum() / len(c) for c in ctrl])
    d = {n_: [round(float(np.nanmean(cs[:, j])), 4), round(float(np.nanmean(cc[:, j])), 4)] for j, n_ in enumerate(NAMES)}; d["AFR_pi_per_kb"] = [round(float(pis.mean()), 4), round(float(pic.mean()), 4)]; return d
CTRL = {}
for tn, f in (("E_like_base4", base_cov), ("H2_new_only", cov_new), ("H2_full", cov_full), ("H2_full_plus_pi", cov_pi)):
    ctrl = match(sub, f); CTRL[tn] = ctrl; US, UC = unit_tables(sub, ctrl, C, nu); g, ci, bb = gap_boot(US, UC)
    out["tiers"][tn] = dict(gap=round(g, 3), ci=np.round(ci, 3).tolist(), p_two_sided=round(float(2 * min((bb >= 0).mean(), (bb <= 0).mean())), 4), balance_S_vs_ctrl=balance(ctrl))
    print(tn, out["tiers"][tn]["gap"], out["tiers"][tn]["ci"], flush=True)
# ---- regression (H2_full controls): per-unit high-frequency deficit vs covariate differences, block bootstrap (10-Mb blocks)
ctrl = CTRL["H2_full"]; US, UC = unit_tables(sub, ctrl, C, nu); MID, HI = masks(100)
hs, ms, hc, mc = US[:, HI].mean(1), US[:, MID].mean(1), UC[:, HI].mean(1), UC[:, MID].mean(1)
okU = (ms > 0) & (mc > 0); y = hs / np.maximum(ms, 1e-9) - hc / np.maximum(mc, 1e-9); w = ms
X = []
for ui in range(nu):
    ss = [s for s in sub if s["u"] == ui]; cc = [c for s, c in zip(sub, ctrl) if s["u"] == ui]
    if not ss: X.append([np.nan] * 7); continue
    ii = np.concatenate([s["ii"] for s in ss]); jj = np.concatenate(cc)
    X.append(list(cov_new(ii) - cov_new(jj)) + [(PI[ii].sum() / len(ii) - PI[jj].sum() / len(jj)) * 1e3])
X = np.array(X); RN = NAMES + ["AFR_pi_per_kb"]; okU &= np.all(np.isfinite(X), 1)
Xs = (X - np.nanmean(X[okU], 0)) / (np.nanstd(X[okU], 0) + 1e-12)
def wls(idx):
    A = np.c_[np.ones(len(idx)), Xs[idx]]; W = w[idx]; beta = np.linalg.lstsq(A * np.sqrt(W)[:, None], y[idx] * np.sqrt(W), rcond=None)[0]; return beta
def wls_level(idx):   # intercept = covariate-balanced deficit when differences are centred at zero (not at their mean)
    A = np.c_[np.ones(len(idx)), (X[idx] / (np.nanstd(X[okU], 0) + 1e-12))]; W = w[idx]; return np.linalg.lstsq(A * np.sqrt(W)[:, None], y[idx] * np.sqrt(W), rcond=None)[0]
idx = np.nonzero(okU)[0]; blk = np.array([hash((U.ch.iloc[i], int(U.unit_s.iloc[i] // 10_000_000))) for i in idx]); ub = np.unique(blk)
r = np.random.default_rng(9); bs_ = []; bl = []
for _ in range(1000):
    pick = r.choice(ub, len(ub)); ii = np.concatenate([idx[blk == b] for b in pick]); bs_.append(wls(ii)); bl.append(wls_level(ii))
bs_ = np.array(bs_); bl = np.array(bl); b0 = wls(idx); b1 = wls_level(idx)
out["regression"] = dict(y="per-unit (HI/MID)_S - (HI/MID)_ctrl, weighted by S MID count; X = standardized S-minus-control covariate differences",
    n_units=int(len(idx)), n_blocks=int(len(ub)), mean_weighted_y=round(float(np.average(y[idx], weights=w[idx])), 4),
    coef={nm_: dict(beta=round(float(b0[k + 1]), 4), ci=np.percentile(bs_[:, k + 1], [2.5, 97.5]).round(4).tolist()) for k, nm_ in enumerate(RN)},
    intercept_at_zero_difference=dict(beta=round(float(b1[0]), 4), ci=np.percentile(bl[:, 0], [2.5, 97.5]).round(4).tolist()))
json.dump(out, open(Hd + "results/stageH2.json", "w"), indent=1, default=float)
print(json.dumps(out["regression"], indent=0)[:2500])
for tn, v in out["tiers"].items(): print(tn, v["balance_S_vs_ctrl"])
