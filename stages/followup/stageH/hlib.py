# Shared helpers for stage H: stage E bins, units, matched controls (same design as stage G: K=10, covariates without recombination).
import numpy as np, pandas as pd
from scipy.stats import hypergeom
E = "/workspace/ghost-dna/followup/stageE/results/"
B = np.load(E + "stageE_bins_hg19.npz"); U = pd.read_csv(E + "S_units_confidence.tsv", sep="\t"); U["ch"] = U.chr19.str[3:]
nbin = len(B["piece"]); order = np.lexsort((B["bin_start"], B["piece"])); bp_ = B["piece"][order]; bs_ = B["bin_start"][order]
key_b = bp_.astype(np.int64) * 10**10 + bs_.astype(np.int64)
def site_bin(piece, pos):
    k = piece.astype(np.int64) * 10**10 + (pos.astype(np.int64) - 1); i = np.searchsorted(key_b, k, "right") - 1
    ok = (i >= 0) & (bp_[np.maximum(i, 0)] == piece) & (pos - 1 < bs_[np.maximum(i, 0)] + 1000); return np.where(ok, order[np.maximum(i, 0)], -1)
def Pm(n, m): return np.array([hypergeom(n, k, m).pmf(np.arange(m + 1)) for k in range(n + 1)])
def masks(m): x = np.arange(m + 1) / m; return (x >= .2) & (x <= .8), (x > .8) & (x < 1)
def exc(c, MID, HI): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
cls = B["cls"]; piece = B["piece"]; ch = B["chrom"]; bst = B["bin_start"]
vc = B["n_vindija_called"].astype(float); ns = B["n_snps"].astype(float); yp = B["n_yri_poly"].astype(float); vd = B["n_vindija_derived"].astype(float)
pieces = {}
for i in order: pieces.setdefault(int(piece[i]), []).append(i)
Spcs = {p: v for p, v in pieces.items() if cls[v[0]] == "S"}; Ppcs = [v for p, v in pieces.items() if cls[v[0]] == "P"]
def base_cov(ii):
    l = len(ii) * 1000.0; c = vc[ii].sum(); return np.array([c / l, np.log(ns[ii].sum() / l * 1e3 + 1), (yp[ii].sum() + 1) / (c + 1) * 1e3, (vd[ii].sum() + 1) / (c + 1) * 1e3])
def make_sub(maxsub=100):
    sub = []
    for ui, r in U.iterrows():
        s, e = int(r.unit_s), int(r.unit_e); cand = [v for v in Spcs.values() if ch[v[0]] == r.ch and bst[v[0]] <= s + 1 and bst[v[-1]] + 1000 >= e]
        if not cand: continue
        v = np.array(cand[0]); bb = bst[v]; inn = v[(bb + 500 >= s) & (bb + 500 <= e)]
        if len(inn) == 0: inn = v[np.argmin(np.abs(bb + 500 - (s + e) / 2)):][:1]
        for a in range(0, len(inn), maxsub): sub.append(dict(u=ui, ii=inn[a:a + maxsub]))
    return sub
def match(sub, covf, K=10, seed=20261216, ncand=3000):
    rng = np.random.default_rng(seed); cache = {}
    def cands(n):
        if n not in cache:
            L = [np.array(v[i0:i0 + n]) for v in Ppcs for i0 in range(0, len(v) - n + 1)]
            if len(L) > ncand: L = [L[j] for j in rng.choice(len(L), ncand, replace=False)]
            cache[n] = (L, np.array([covf(x) for x in L]))
        return cache[n]
    Sc = np.array([covf(s["ii"]) for s in sub]); ok = np.all(np.isfinite(Sc), 0); sd = Sc.std(0) + 1e-9
    out = []
    for s, c in zip(sub, Sc):
        L, cv = cands(len(s["ii"])); d = np.nansum((((cv - c) / sd) ** 2)[:, ok], 1); pick = np.argsort(d)[:K]; out.append(np.concatenate([L[j] for j in pick]))
    return out
def unit_tables(sub, ctrl, C, nu):
    US = np.zeros((nu,) + C.shape[1:]); UC = np.zeros((nu,) + C.shape[1:])
    for s, cc in zip(sub, ctrl): US[s["u"]] += C[s["ii"]].sum(0); UC[s["u"]] += C[cc].sum(0) / 10.0
    return US, UC
def gap_boot(US, UC, m=100, idx=None, NB=2000, seed=1):
    MID, HI = masks(m); idx = np.arange(len(US)) if idx is None else np.asarray(idx)
    g = exc(US[idx].sum(0), MID, HI) - exc(UC[idx].sum(0), MID, HI); r = np.random.default_rng(seed)
    bb = np.array([exc(US[idx[b]].sum(0), MID, HI) - exc(UC[idx[b]].sum(0), MID, HI) for b in r.integers(0, len(idx), (NB, len(idx)))]); bb = bb[np.isfinite(bb)]
    return float(g), [float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))], bb
