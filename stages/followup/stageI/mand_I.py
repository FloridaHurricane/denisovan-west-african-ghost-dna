# Stage G analysis: the stage B/E statistic per population (YRI 1KG, Yoruba/Mandenka/Biaka/Mbuti/San HGDP) at the same
# Vindija-derived sites, same TRACE shared units, same matched controls. UNTESTED-HYPOTHESIS WORK.
import numpy as np, pandas as pd, json
from scipy.stats import hypergeom
G = "/workspace/ghost-dna/followup/stageG/"; E = "/workspace/ghost-dna/followup/stageE/results/"
B = np.load(E + "stageE_bins_hg19.npz"); V = np.load(E + "stageE_vindija_derived_sites_hg19.npz"); Z = np.load(G + "results/stageG_sites.npz")
U = pd.read_csv(E + "S_units_confidence.tsv", sep="\t"); U["ch"] = U.chr19.str[3:]
POPS = list(Z["pops"]); rng = np.random.default_rng(20261216); K = 10; MAXSUB = 100; NBOOT = 2000
def Pm(n, m): return np.array([hypergeom(n, k, m).pmf(np.arange(m + 1)) for k in range(n + 1)])
def masks(m): x = np.arange(m + 1) / m; return (x >= .2) & (x <= .8), (x > .8) & (x < 1)
def exc(c, MID, HI): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
# ---- site -> bin
nbin = len(B["piece"]); order = np.lexsort((B["bin_start"], B["piece"])); bp_ = B["piece"][order]; bs_ = B["bin_start"][order]
key_b = bp_.astype(np.int64) * 10**10 + bs_.astype(np.int64)
def site_bin(piece, pos):
    k = piece.astype(np.int64) * 10**10 + (pos.astype(np.int64) - 1); i = np.searchsorted(key_b, k, "right") - 1
    ok = (i >= 0) & (bp_[np.maximum(i, 0)] == piece) & (pos - 1 < bs_[np.maximum(i, 0)] + 1000); return np.where(ok, order[np.maximum(i, 0)], -1)
# ---- orientation of derived allele from stage E YRI derived counts (1KG, 216 haplotypes)
idx = Z["idx"]; ac = Z["ac"].astype(float); an = Z["an"].astype(float); dY = V["dYRI"][idx].astype(float)
fy = ac[:, 0] / an[:, 0] * 216; alt_d = np.abs(fy - dY); ref_d = np.abs(216 - fy - dY)
orient_alt = (alt_d < ref_d) & (alt_d <= 6); orient_ref = (ref_d < alt_d) & (ref_d <= 6); good = orient_alt | orient_ref
dc = np.where(orient_alt[:, None], ac, an - ac)
sb = site_bin(V["piece"][idx], V["pos"][idx]); good &= sb >= 0
w = np.where(V["arch"][idx] == 2, 1.0, 0.5)
qc = {"sites_stageE": int(len(V["pos"])), "sites_found_v2": int(len(idx)), "oriented_alt": int(orient_alt.sum()), "oriented_ref": int(orient_ref.sum()), "used": int(good.sum()),
      "haplotypes": {p: int(np.median(an[:, i])) for i, p in enumerate(POPS)}}
# ---- per-bin CSFS per population at projection m
def bin_csfs(col, m, n=None):
    n = int(np.median(an[:, col])) if n is None else n; P = Pm(n, m); C = np.zeros((nbin, m + 1))
    ok = good & (an[:, col] == n); d = np.clip(dc[ok, col].astype(int), 0, n)
    np.add.at(C, sb[ok], w[ok, None] * P[d]); return C, int(ok.sum())
# ---- units / sub-units and matched controls (stage E design; covariates without recombination: Vindija-called density,
# SNP density, YRI-polymorphic per called site, Vindija-derived per called site)
cls = B["cls"]; piece = B["piece"]; ch = B["chrom"]; bst = B["bin_start"]
vc = B["n_vindija_called"].astype(float); ns = B["n_snps"].astype(float); yp = B["n_yri_poly"].astype(float); vd = B["n_vindija_derived"].astype(float)
pieces = {}
for i in order: pieces.setdefault(int(piece[i]), []).append(i)
def cov(ii):
    l = len(ii) * 1000.0; c = vc[ii].sum(); return np.array([c / l, np.log(ns[ii].sum() / l * 1e3 + 1), (yp[ii].sum() + 1) / (c + 1) * 1e3, (vd[ii].sum() + 1) / (c + 1) * 1e3])
Spcs = {p: v for p, v in pieces.items() if cls[v[0]] == "S"}; Ppcs = [v for p, v in pieces.items() if cls[v[0]] == "P"]
sub = []
for ui, r in U.iterrows():
    s, e = int(r.unit_s), int(r.unit_e); cand = [v for v in Spcs.values() if ch[v[0]] == r.ch and bst[v[0]] <= s + 1 and bst[v[-1]] + 1000 >= e]
    if not cand: continue
    v = np.array(cand[0]); bb = bst[v]; inn = v[(bb + 500 >= s) & (bb + 500 <= e)]
    if len(inn) == 0: inn = v[np.argmin(np.abs(bb + 500 - (s + e) / 2)):][:1]
    for a in range(0, len(inn), MAXSUB): sub.append(dict(u=ui, ii=inn[a:a + MAXSUB]))
cache = {}
def cands(n):
    if n not in cache:
        L = [np.array(v[i0:i0 + n]) for v in Ppcs for i0 in range(0, len(v) - n + 1)]
        if len(L) > 3000: L = [L[j] for j in rng.choice(len(L), 3000, replace=False)]
        cache[n] = (L, np.array([cov(x) for x in L]))
    return cache[n]
Scov = np.array([cov(s["ii"]) for s in sub]); sd = Scov.std(0) + 1e-9
for s, c in zip(sub, Scov):
    L, cv = cands(len(s["ii"])); pick = np.argsort((((cv - c) / sd) ** 2).sum(1))[:K]; s["ctrl"] = np.concatenate([L[j] for j in pick])
nu = len(U); print("units", nu, "sub-units", len(sub), flush=True)
def unit_tables(C):
    US = np.zeros((nu, C.shape[1])); UC = np.zeros((nu, C.shape[1]))
    for s in sub: US[s["u"]] += C[s["ii"]].sum(0); UC[s["u"]] += C[s["ctrl"]].sum(0)
    return US, UC
BI = np.random.default_rng(1).integers(0, nu, (NBOOT, nu))
def gap(US, UC, m, idxs=None):
    MID, HI = masks(m); ii = np.arange(nu) if idxs is None else idxs
    g = exc(US[ii].sum(0), MID, HI) - exc(UC[ii].sum(0), MID, HI)
    bb = np.array([exc(US[ii][b % len(ii)].sum(0), MID, HI) - exc(UC[ii][b % len(ii)].sum(0), MID, HI) for b in BI]) if idxs is None else \
         np.array([exc(US[ii[b]].sum(0), MID, HI) - exc(UC[ii[b]].sum(0), MID, HI) for b in np.random.default_rng(2).integers(0, len(ii), (NBOOT, len(ii)))])
    return g, bb

# ---- Stage I add-on: is Mandenka ~0 just sample-size noise? Draw pseudo-samples of 42 haplotypes from YRI (212) per site (hypergeometric) and recompute.
import sys
res = {}
mi = POPS.index("Mandenka"); nM = qc["haplotypes"]["Mandenka"]
for m in (12, 24):
    C, n_ = bin_csfs(mi, m); US, UC = unit_tables(C); MID, HI = masks(m); res["Mandenka_m%d" % m] = round(exc(US.sum(0), MID, HI) - exc(UC.sum(0), MID, HI), 3)
    C, n_ = bin_csfs(0, m); US, UC = unit_tables(C); res["YRI_m%d" % m] = round(exc(US.sum(0), MID, HI) - exc(UC.sum(0), MID, HI), 3)
nY = int(np.median(an[:, 0])); ok = good & (an[:, 0] == nY); d = np.clip(dc[ok, 0].astype(int), 0, nY); sbk = sb[ok]; wk = w[ok]
R = np.random.default_rng(99); sims = {12: [], 24: []}; NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 200
P12 = Pm(nM, 12); P24 = Pm(nM, 24)
for rep in range(NREP):
    dd = R.hypergeometric(d, nY - d, nM)
    for m, Pp in ((12, P12), (24, P24)):
        C = np.zeros((nbin, m + 1)); np.add.at(C, sbk, wk[:, None] * Pp[dd]); US, UC = unit_tables(C); MID, HI = masks(m)
        sims[m].append(exc(US.sum(0), MID, HI) - exc(UC.sum(0), MID, HI))
for m in (12, 24):
    a = np.array(sims[m]); res["pseudoYRI%d_m%d" % (nM, m)] = dict(mean=round(float(a.mean()), 3), sd=round(float(a.std()), 3), q025=round(float(np.percentile(a, 2.5)), 3), q975=round(float(np.percentile(a, 97.5)), 3),
        frac_ge_mandenka=round(float((a >= res["Mandenka_m%d" % m]).mean()), 4), reps=NREP)
json.dump(res, open("/workspace/ghost-dna/followup/stageI/results/stageI_mandenka_samplesize.json", "w"), indent=1)
print(json.dumps(res))
