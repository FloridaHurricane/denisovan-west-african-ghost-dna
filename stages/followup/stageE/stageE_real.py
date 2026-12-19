# Stage E: stratify TRACE shared_all6 units by TRACE confidence and rerun the stage B shared-vs-matched-control contrast
# per stratum. UNTESTED-HYPOTHESIS WORK. Same statistic as stage B: YRI CSFS of Vindija-derived alleles (weight 1 hom / 0.5 het),
# hypergeometric projection 216 -> 100 chromosomes, excess = mean(bins >80%, <100%) / mean(bins 20-80%). Controls: K=10 nearest runs
# in the pool windows, matched on length (1-kb bins) + 5 standardized covariates (as stage B tiers M1/M2); bootstrap over S units (2000, paired).
import numpy as np, pandas as pd, json, glob, os, sys
from scipy.stats import hypergeom
E = "/workspace/ghost-dna/followup/stageE/"; SC = E + "scratch/"; OUT = E + "results/"
BIN = 1000; MAXSUB = 100; NY = 216; NP = 100; K = int(os.environ.get("K", 10)); rng = np.random.default_rng(20261216)
Pm = np.array([hypergeom(NY, k, NP).pmf(np.arange(NP + 1)) for k in range(NY + 1)])
x = np.arange(NP + 1) / NP; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
sets = json.load(open("/workspace/ghost-dna/followup/stageB/sets_BC_hg19.json")); S = sorted([(c[3:], s, e) for c, s, e in sets["S"]], key=lambda t: (int(t[0]), t[1]))
U = pd.read_csv(OUT + "S_units_confidence.tsv", sep="\t"); U["ch"] = U.chr19.str[3:]
Uk = {(r.ch, int(r.unit_s)): i for i, r in enumerate(U.itertuples())}
# ---- pieces -> per-1kb-bin tables
maps = {}
def cm_at(ch, p):
    if ch not in maps: a = np.loadtxt(SC + "plink.chr%s.GRCh37.map" % ch, usecols=(2, 3)); maps[ch] = (a[:, 1], a[:, 0])
    return np.interp(p, *maps[ch])
runs = []   # contiguous pieces: dict(ch, beg, cls, arrays per bin)
for f in glob.glob(SC + "reg/*.npz"):
    z = np.load(f); ch = os.path.basename(f).split("_")[0]; beg = int(z["beg"]); nb = len(z["n_all"]); pos = z["pos"]
    bi = (pos - 1 - beg) // BIN if len(pos) else np.zeros(0, int)
    C = np.zeros((nb, NP + 1)); nvd = np.bincount(bi, minlength=nb)[:nb].astype(float) if len(pos) else np.zeros(nb)
    if len(pos):
        w = np.where(z["arch"] == 2, 1.0, 0.5); P = Pm[z["dYRI"]]
        for j in np.unique(bi): m = bi == j; C[j] = (w[m, None] * P[m]).sum(0)
    runs.append(dict(ch=ch, beg=beg, cls=str(z["cls"]), nb=nb, n_all=z["n_all"].astype(float), n_yp=z["n_yp"].astype(float), n_vc=z["n_vc"].astype(float), nvd=nvd, C=C, pos=pos, bi=bi,
                     w=np.where(z["arch"] == 2, 1.0, 0.5) if len(pos) else np.zeros(0), dY=z["dYRI"] if len(pos) else np.zeros(0, int)))
print("pieces", len(runs), "S", sum(r["cls"] == "S" for r in runs), "P", sum(r["cls"] == "P" for r in runs), flush=True)
def covs(pc, i0, n):
    sl = slice(i0, i0 + n); l = n * BIN; vc = pc["n_vc"][sl].sum(); s0 = pc["beg"] + i0 * BIN
    return np.array([np.log(max(cm_at(pc["ch"], s0 + l) - cm_at(pc["ch"], s0), 0) / (l / 1e6) + 0.01), vc / l, np.log(pc["n_all"][sl].sum() / l * 1e3 + 1),
                     (pc["n_yp"][sl].sum() + 1) / (vc + 1) * 1e3, (pc["nvd"][sl].sum() + 1) / (vc + 1) * 1e3])
# ---- S sub-units: split each unit into runs of <= MAXSUB bins; spectrum = sites inside the unit span; covariates from bins whose centre is in the span
Spieces = [p for p in runs if p["cls"] == "S"]
sub = []   # (unit index, piece, i0, n, spectrum)
nobin = 0
for ui, r in U.iterrows():
    ch = r.ch; s, e = int(r.unit_s), int(r.unit_e)
    pc = next((p for p in Spieces if p["ch"] == ch and p["beg"] < s + 1 and p["beg"] + p["nb"] * BIN >= e), None)
    if pc is None: nobin += 1; continue
    i0 = max(0, int(np.ceil((s - pc["beg"]) / BIN - 0.5))); i1 = min(pc["nb"], int(np.floor((e - pc["beg"]) / BIN + 0.5)))
    n = max(1, i1 - i0)
    m = (pc["pos"] >= s) & (pc["pos"] <= e)
    spec_all = (pc["w"][m, None] * Pm[pc["dY"][m]]).sum(0) if m.any() else np.zeros(NP + 1)
    # split into sub-runs for matching; allocate sites to sub-run by position
    for a in range(i0, i0 + n, MAXSUB):
        nn = min(MAXSUB, i0 + n - a); lo_p = pc["beg"] + a * BIN; hi_p = pc["beg"] + (a + nn) * BIN
        if a == i0: lo_p = s
        if a + nn >= i0 + n: hi_p = e
        mm = (pc["pos"] >= lo_p) & (pc["pos"] <= hi_p)
        spec = (pc["w"][mm, None] * Pm[pc["dY"][mm]]).sum(0) if mm.any() else np.zeros(NP + 1)
        sub.append(dict(u=ui, pc=pc, i0=a, n=nn, spec=spec, cov=covs(pc, a, nn)))
print("S units without piece:", nobin, "sub-units", len(sub), flush=True)
# ---- pool candidates
Ppieces = [p for p in runs if p["cls"] == "P"]
cache = {}
def cands(n):
    if n in cache: return cache[n]
    L = []
    for pi, pc in enumerate(Ppieces):
        for i0 in range(0, pc["nb"] - n + 1): L.append((pi, i0))
    if len(L) > 3000: L = [L[j] for j in rng.choice(len(L), 3000, replace=False)]
    cv = np.array([covs(Ppieces[pi], i0, n) for pi, i0 in L]) if L else np.zeros((0, 5)); cache[n] = (L, cv); return cache[n]
Scov = np.array([s["cov"] for s in sub]); sd = Scov.std(0) + 1e-9
def match(cols):
    out = []
    for s in sub:
        L, cv = cands(s["n"])
        if not len(L): out.append([]); continue
        d = (((cv[:, cols] - s["cov"][cols]) / sd[cols]) ** 2).sum(1); pick = np.argsort(d)[:K]
        out.append([L[p] for p in pick])
    return out
def ctrl_spec(sel): return sum((Ppieces[pi]["C"][i0:i0 + s["n"]].sum(0) for pi, i0 in sel for s in [None]), np.zeros(NP + 1)) if False else None
nu = len(U)
US = np.zeros((nu, NP + 1))
for s in sub: US[s["u"]] += s["spec"]
res = {"n_units": nu, "n_sub": len(sub), "pool_windows": len(Ppieces), "pool_Mb": round(sum(p["nb"] for p in Ppieces) * BIN / 1e6, 1), "tiers": {}}
UCs = {}; ctrlcov = {}
for tn, cols in (("M1", [0, 1, 2, 3]), ("M2", [0, 1, 2, 3, 4]), ("M0", None)):
    UC = np.zeros((nu, NP + 1)); cc = []
    if cols is None:
        sels = []
        for s in sub:
            L, cv = cands(s["n"]); sels.append([L[p] for p in rng.choice(len(L), min(K, len(L)), replace=False)] if len(L) else [])
    else: sels = match(cols)
    for s, sel in zip(sub, sels):
        for pi, i0 in sel: UC[s["u"]] += Ppieces[pi]["C"][i0:i0 + s["n"]].sum(0)
        if sel: cc.append(np.mean([covs(Ppieces[pi], i0, s["n"]) for pi, i0 in sel], 0))
    UCs[tn] = UC; ctrlcov[tn] = np.mean(cc, 0).round(3).tolist() if cc else None
    res["tiers"][tn] = dict(ctrl_cov=ctrlcov[tn])
res["S_cov"] = Scov.mean(0).round(3).tolist()
np.savez_compressed(OUT + "unit_spectra.npz", US=US, **{"UC_" + k: v for k, v in UCs.items()})
# ---- statistics
NB = 2000
def contrast(idx, UC, B=NB, seed=1):
    r = np.random.default_rng(seed); idx = np.asarray(idx); n = len(idx)
    if n < 3: return None
    bi = r.integers(0, n, (B, n)); sS = US[idx]; cC = UC[idx]
    bS = np.array([exc(sS[b].sum(0)) for b in bi]); bC = np.array([exc(cC[b].sum(0)) for b in bi]); d = bS - bC
    d = d[np.isfinite(d)]
    es, ec = exc(sS.sum(0)), exc(cC.sum(0))
    return dict(n_units=int(n), Mb=round(float(U.bp.values[idx].sum() / 1e6), 2), mid_sites_per_bin=round(float(sS.sum(0)[MID].mean()), 1), S_excess=round(es, 3),
                S_ci=np.percentile(bS[np.isfinite(bS)], [2.5, 97.5]).round(3).tolist(), ctrl_excess=round(ec, 3), gap=round(es - ec, 3),
                gap_ci=np.percentile(d, [2.5, 97.5]).round(3).tolist(), p_two_sided=round(float(2 * min((d >= 0).mean(), (d <= 0).mean())), 4), _boot=d)
def tert(v, w=None):
    v = np.asarray(v, float); w = U.bp.values.astype(float) if w is None else w
    o = np.argsort(v); cw = np.cumsum(w[o]) / w.sum(); t = np.zeros(len(v), int)
    t[o] = np.where(cw <= 1 / 3, 0, np.where(cw <= 2 / 3, 1, 2)); return t
strata = {}
for var in ("post_mean", "post_minpop", "len_mean", "n_minpop"):
    t = tert(U[var].values)
    for k, nm in enumerate(("low", "mid", "high")):
        strata["%s_%s" % (var, nm)] = np.nonzero(t == k)[0]
    res.setdefault("cutoffs", {})[var] = [round(float(np.percentile(U[var], q)), 3) for q in (100 / 3, 200 / 3)]
hq = ((U.post_mean >= U.post_mean.median()) & (U.post_minpop >= U.post_minpop.median()) & (U.len_mean >= U.len_mean.median())).values
strata["strict_all3_aboveMedian"] = np.nonzero(hq)[0]; strata["not_strict"] = np.nonzero(~hq)[0]
strata["post_mean_ge0.97"] = np.nonzero((U.post_mean >= 0.97).values)[0]; strata["post_mean_lt0.97"] = np.nonzero((U.post_mean < 0.97).values)[0]
strata["post_minpop_ge0.95"] = np.nonzero((U.post_minpop >= 0.95).values)[0]; strata["post_minpop_lt0.95"] = np.nonzero((U.post_minpop < 0.95).values)[0]
strata["all"] = np.arange(nu)
for tn in ("M1", "M2", "M0"):
    res["tiers"][tn]["strata"] = {}; boots = {}
    for nm, idx in strata.items():
        c = contrast(idx, UCs[tn]); 
        if c is None: continue
        boots[nm] = c.pop("_boot"); res["tiers"][tn]["strata"][nm] = c
    res["tiers"][tn]["strata_names"] = list(strata)
# trend: high minus low tertile gap difference (independent strata -> independent bootstrap)
def dgap(a, b, UC):
    ca = contrast(strata[a], UC, seed=11); cb = contrast(strata[b], UC, seed=12)
    da = ca.pop("_boot"); db = cb.pop("_boot"); dd = da - db; return dict(diff=round(ca["gap"] - cb["gap"], 3), ci=np.percentile(dd, [2.5, 97.5]).round(3).tolist(), p=round(float(2 * min((dd >= 0).mean(), (dd <= 0).mean())), 4))
res["high_minus_low"] = {v: dgap(v + "_high", v + "_low", UCs["M1"]) for v in ("post_mean", "post_minpop", "len_mean", "n_minpop")}
res["high_minus_low"]["strict_vs_not"] = dgap("strict_all3_aboveMedian", "not_strict", UCs["M1"])
# stage-B pooled control (fixed spectrum) sensitivity: S stratum excess minus stage B ctrl excess
cB = np.load("/workspace/ghost-dna/followup/stageB/results/ctrl_spectrum_M1_length+recomb+mappability+genealogy.npy"); res["stageB_pooled_ctrl_excess"] = round(exc(cB), 3)
res["vs_stageB_pooled"] = {}
for nm, idx in strata.items():
    r_ = np.random.default_rng(5); n = len(idx)
    if n < 3: continue
    bi = r_.integers(0, n, (NB, n)); bS = np.array([exc(US[idx][b].sum(0)) for b in bi]); es = exc(US[idx].sum(0))
    res["vs_stageB_pooled"][nm] = dict(S_excess=round(es, 3), gap=round(es - exc(cB), 3), gap_ci_S_only=np.percentile(bS - exc(cB), [2.5, 97.5]).round(3).tolist())
# covariate balance per stratum (S side, unit-mean over sub-units)
bal = {}
for nm in ("post_mean_low", "post_mean_mid", "post_mean_high", "all"):
    ids = set(strata[nm].tolist()); cv = np.array([s["cov"] for s in sub if s["u"] in ids]); bal[nm] = cv.mean(0).round(3).tolist()
res["S_cov_by_stratum"] = bal
json.dump(res, open(OUT + "stageE_real.json", "w"), indent=1, default=float)
for tn in ("M1", "M2", "M0"):
    print("==", tn, "ctrl cov", res["tiers"][tn]["ctrl_cov"], "S cov", res["S_cov"])
    for nm, c in res["tiers"][tn]["strata"].items(): print("%-26s n=%3d %5.1fMb sites/bin %6.1f S %.2f %s ctrl %.2f gap %+.2f %s p=%.3f" % (nm, c["n_units"], c["Mb"], c["mid_sites_per_bin"], c["S_excess"], c["S_ci"], c["ctrl_excess"], c["gap"], c["gap_ci"], c["p_two_sided"]))
print("high-low", json.dumps(res["high_minus_low"]))
print("stageB pooled ctrl", res["stageB_pooled_ctrl_excess"]); print(json.dumps({k: v for k, v in res["vs_stageB_pooled"].items() if k.startswith("post_mean") or k == "all"}))
