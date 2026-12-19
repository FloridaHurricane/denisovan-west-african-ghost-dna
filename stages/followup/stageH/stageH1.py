# Stage H1: artifact diagnostics on existing data (UNTESTED-HYPOTHESIS WORK). shared_all6 units vs matched controls.
import numpy as np, json, gzip, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); from hlib import *
Hd = "/workspace/ghost-dna/followup/stageH/"; S1 = np.load(Hd + "results/stageH_1kg_sites.npz")
nu = len(U); sub = make_sub(); ctrl = match(sub, base_cov); print("sub-units", len(sub), flush=True)
out = {}
# ---------- per-bin tables from 1KG sites (AFR, 1322 haplotypes)
sb = site_bin(S1["piece"], S1["pos"]); ok = sb >= 0
afr = S1["afr"]; ac = S1["ac"]; aa = S1["aa"]; ref = S1["ref"]; alt = S1["alt"]
pol = ok & ((aa == ref) | (aa == alt)); der = np.where(aa == ref, afr, 1322 - afr)
seg = pol & (der > 0) & (der < 1322)
P = Pm(1322, 100)
SFS = np.zeros((nbin, 101)); np.add.at(SFS, sb[seg], P[der[seg]])          # unconditional derived SFS, projected to 100
fold = ok & (afr > 0) & (afr < 1322); p = afr / 1322.0
PI = np.bincount(sb[fold], weights=(2 * p * (1 - p) * 1322 / 1321)[fold], minlength=nbin)   # AFR heterozygosity (pi) per bin
NSEG = np.bincount(sb[fold], minlength=nbin).astype(float)
SNP = np.bincount(sb[ok], minlength=nbin).astype(float); SING = np.bincount(sb[ok & (ac == 1)], minlength=nbin).astype(float)
# ---------- (a) full conditional SFS (Vindija-derived, stage E YRI 1KG proj 100) + Tajima's D
C = B["csfs_proj100"].astype(float); US, UC = unit_tables(sub, ctrl, C, nu)
fs, fc = US.sum(0), UC.sum(0); ns_, nc_ = fs[1:100] / fs[1:100].sum(), fc[1:100] / fc[1:100].sum()
x = np.arange(1, 100) / 100
bands = {"1-19%": (x < .2), "20-50%": (x >= .2) & (x < .5), "50-80%": (x >= .5) & (x <= .8), "81-99%": (x > .8)}
r = np.random.default_rng(4); BI = r.integers(0, nu, (2000, nu))
def band_boot(US, UC):
    res = {}
    for nm, m in bands.items():
        f = lambda a, b: (a[1:100][m].sum() / a[1:100].sum()) / (b[1:100][m].sum() / b[1:100].sum())
        bb = np.array([f(US[b].sum(0), UC[b].sum(0)) for b in BI]); res[nm] = dict(S_over_ctrl=round(float(f(US.sum(0), UC.sum(0))), 3), ci=np.percentile(bb, [2.5, 97.5]).round(3).tolist())
    return res
out["a_conditional_SFS_share_ratio"] = band_boot(US, UC)
out["a_conditional_SFS_S"] = ns_.round(5).tolist(); out["a_conditional_SFS_ctrl"] = nc_.round(5).tolist()
def tajd(sfs, n=100):
    k = np.arange(1, n); S = sfs[1:n].sum(); tp = (sfs[1:n] * k * (n - k)).sum() / (n * (n - 1) / 2); a1 = (1 / k).sum(); a2 = (1 / k**2).sum()
    b1 = (n + 1) / (3 * (n - 1)); b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1)); c1 = b1 - 1 / a1; c2 = b2 - (n + 2) / (a1 * n) + a2 / a1**2; e1 = c1 / a1; e2 = c2 / (a1**2 + a2)
    return (tp - S / a1) / np.sqrt(e1 * S + e2 * S * (S - 1))
USu, UCu = unit_tables(sub, ctrl, SFS, nu)
def tajD_norm(sfs): return tajd(sfs) / np.sqrt(sfs[1:100].sum())   # per-site scale (D grows with S); report both
bb = np.array([tajd(USu[b].sum(0)) - tajd(UCu[b].sum(0)) for b in BI])
out["a_tajimasD_unconditional_AFR_proj100"] = dict(S=round(float(tajd(USu.sum(0))), 2), ctrl=round(float(tajd(UCu.sum(0))), 2), diff_ci=np.percentile(bb, [2.5, 97.5]).round(2).tolist(),
    S_norm=round(float(tajD_norm(USu.sum(0))), 4), ctrl_norm=round(float(tajD_norm(UCu.sum(0))), 4),
    note="D on pooled spectra; pooled D scales with sqrt(S), so S_norm/ctrl_norm (D/sqrt(S)) is the comparable shape measure")
bbn = np.array([tajD_norm(USu[b].sum(0)) - tajD_norm(UCu[b].sum(0)) for b in BI]); out["a_tajimasD_unconditional_AFR_proj100"]["norm_diff_ci"] = np.percentile(bbn, [2.5, 97.5]).round(4).tolist()
# per-unit Tajima's D (median over units)
pud = lambda T: np.array([tajd(t) if t[1:100].sum() > 5 else np.nan for t in T]); dS, dC = pud(USu), pud(UCu)
out["a_tajimasD_per_unit_median"] = dict(S=round(float(np.nanmedian(dS)), 3), ctrl=round(float(np.nanmedian(dC)), 3), paired_median_diff=round(float(np.nanmedian(dS - dC)), 3))
# ---------- (b) unconditional SFS: high-frequency excess with no archaic filter, and Vindija sharing rate
g, ci, _ = gap_boot(USu, UCu); out["b_unconditional_gap_AFR"] = dict(gap=round(g, 3), ci=np.round(ci, 3).tolist(), S_excess=round(exc(USu.sum(0), *masks(100)), 3), ctrl_excess=round(exc(UCu.sum(0), *masks(100)), 3))
out["b_unconditional_SFS_share_ratio"] = band_boot(USu, UCu)
g, ci, _ = gap_boot(US, UC); out["stageE_gap_this_matching"] = dict(gap=round(g, 3), ci=np.round(ci, 3).tolist())
def rate(num, den):
    a, b = unit_tables(sub, ctrl, num[:, None], nu); c, d = unit_tables(sub, ctrl, den[:, None], nu)
    f = lambda i: (a[i].sum() / c[i].sum()) / (b[i].sum() / d[i].sum()); bb = np.array([f(bi) for bi in BI])
    return dict(S=round(float(a.sum() / c.sum()), 4), ctrl=round(float(b.sum() / d.sum()), 4), ratio=round(float(f(np.arange(nu))), 3), ci=np.percentile(bb, [2.5, 97.5]).round(3).tolist())
V = np.load(E + "stageE_vindija_derived_sites_hg19.npz"); vsb = site_bin(V["piece"], V["pos"]); vpoly = (vsb >= 0) & (V["dYRI"] > 0) & (V["dYRI"] < 216)
VDP = np.bincount(vsb[vpoly], minlength=nbin).astype(float)
out["b_vindija_derived_per_called_site"] = rate(vd, vc)
out["b_vindija_derived_among_YRI_polymorphic"] = rate(VDP, yp)
out["b_note"] = "Denisovan sharing not computed: no Denisovan genotypes in the data we hold (would need a new download)."
# ---------- (c) stratify the stage E gap by unit covariates (tertiles over units, bp-weighted not used)
cyto = [l.split() for l in gzip.open(Hd + "scratch/cytoBand_hg19.txt.gz", "rt")]
cen = {}; clen = {}
for c_, s_, e_, *_rest in cyto:
    clen[c_] = max(clen.get(c_, 0), int(e_))
    if _rest[-1] == "acen": cen.setdefault(c_, []).extend([int(s_), int(e_)])
def unit_cov():
    rows = []
    for ui, r_ in U.iterrows():
        ii = [s["ii"] for s in sub if s["u"] == ui]
        if not ii: rows.append([np.nan] * 5); continue
        ii = np.concatenate(ii); l = len(ii) * 1000.0; c_ = "chr" + r_.ch; mid = (r_.unit_s + r_.unit_e) / 2
        dcen = min(abs(mid - min(cen[c_])), abs(mid - max(cen[c_]))); dtel = min(mid, clen[c_] - mid)
        rows.append([SNP[ii].sum() / l * 1e3, PI[ii].sum() / l * 1e3, SING[ii].sum() / max(SNP[ii].sum(), 1), dcen / 1e6, dtel / 1e6])
    return np.array(rows)
UV = unit_cov(); names = ["SNP_density_per_kb", "AFR_pi_per_kb", "singleton_fraction", "dist_centromere_Mb", "dist_telomere_Mb"]
# S vs matched-control means for these covariates
cvS = {}; 
for j, nm in enumerate(names[:3]):
    num = [SNP, PI, SING][j]; den = [np.ones(nbin) * 1000, np.ones(nbin) * 1000, SNP][j]; cvS[nm] = rate(num, den)
out["c_S_vs_ctrl_covariates"] = cvS
strat = {}
for j, nm in enumerate(names):
    v = UV[:, j]; q1, q2 = np.nanpercentile(v, [100 / 3, 200 / 3])
    for lab, m in (("low", v <= q1), ("mid", (v > q1) & (v <= q2)), ("high", v > q2)):
        g, ci, _ = gap_boot(US, UC, idx=np.nonzero(m)[0]); strat["%s_%s" % (nm, lab)] = dict(n_units=int(m.sum()), gap=round(g, 3), ci=np.round(ci, 3).tolist(), cut=[round(float(q1), 3), round(float(q2), 3)])
out["c_strata"] = strat
# drop outlier units (top 5% pi or bottom 5% SNP density)
keep = (UV[:, 1] <= np.nanpercentile(UV[:, 1], 95)) & (UV[:, 0] >= np.nanpercentile(UV[:, 0], 5))
g, ci, _ = gap_boot(US, UC, idx=np.nonzero(keep)[0]); out["c_drop_outliers"] = dict(n_units=int(keep.sum()), gap=round(g, 3), ci=np.round(ci, 3).tolist())
json.dump(out, open(Hd + "results/stageH1.json", "w"), indent=1, default=float)
np.savez_compressed(Hd + "results/stageH1_unit_tables.npz", US=US, UC=UC, USu=USu, UCu=UCu, UV=UV)
for k, v in out.items():
    if k.startswith("a_conditional_SFS_S") or k.startswith("a_conditional_SFS_ctrl"): continue
    print(k, json.dumps(v)[:900])
