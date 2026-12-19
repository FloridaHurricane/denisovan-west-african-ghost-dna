# Stage B: shared-tract audit with matched controls. UNTESTED-HYPOTHESIS WORK.
# Question: is the depleted YRI high-frequency excess in TRACE all-human ("shared") ghost tracts explained by region
# properties (length, recombination, mappability, genealogy-quality proxies), or does it survive matching?
import numpy as np, json, glob, os, sys
from scipy.stats import hypergeom
B = "/workspace/ghost-dna/followup/stageB/"; SC = B + "scratch/"; OUT = B + "results/"
BIN = 10000; rng = np.random.default_rng(20261216)
sets = json.load(open(B + "sets_BC_hg19.json"))
S = sets["S"]
# ---- load pieces
pieces = []
for f in glob.glob(SC + "reg/*.npz"):
    z = np.load(f); ch, beg, end = os.path.basename(f)[:-4].split("_"); beg = int(beg); end = int(end)
    pieces.append(dict(ch=ch, beg=beg, end=end, z={k: z[k] for k in z.files}))
print("pieces", len(pieces))
# ---- recombination map (HapMap II b37 via Beagle plink maps): cM at position
maps = {}
def cm_at(ch, x):
    if ch not in maps:
        a = np.loadtxt(SC + "plink.chr%s.GRCh37.map" % ch, usecols=(2, 3)); maps[ch] = (a[:, 1], a[:, 0])
    p, c = maps[ch]; return np.interp(x, p, c)
# ---- bins: covariates + per-bin CSFS sums (YRI projected to 100 chromosomes, Vindija weight 1 / 0.5)
NY = 216; NP = 100
P = np.array([hypergeom(NY, k, NP).pmf(np.arange(NP + 1)) for k in range(NY + 1)])
bins = []   # (ch, start, end, n_all, n_yp, n_vc, n_vder, cm)
binsites = []
Sd = {}
for c, s, e in S: Sd.setdefault(c[3:], []).append((s, e))
for k in Sd: Sd[k] = np.array(sorted(Sd[k]))
def inS(ch, pos):
    a = Sd.get(ch)
    if a is None: return np.zeros(len(pos), bool)
    i = np.searchsorted(a[:, 0], pos, side="right") - 1
    ok = i >= 0; out = np.zeros(len(pos), bool)
    out[ok] = pos[ok] <= a[i[ok], 1]
    return out
def S_overlap(ch, s, e):
    a = Sd.get(ch)
    if a is None: return 0
    o = np.clip(np.minimum(a[:, 1], e) - np.maximum(a[:, 0], s), 0, None); return int(o.sum())
for pc in pieces:
    z = pc["z"]; nb = len(z["n_all"])
    pos = z["pos"]; arch = z.get("arch", np.zeros(0)); dY = z.get("dYRI", np.zeros(0, int)); hc = z.get("hiconf", np.zeros(0, bool))
    bi = (pos - 1 - pc["beg"]) // BIN if len(pos) else np.zeros(0, int)
    sIn = inS(pc["ch"], pos) if len(pos) else np.zeros(0, bool)
    for j in range(nb):
        s = pc["beg"] + j * BIN; e = min(pc["end"], s + BIN)
        m = bi == j
        bins.append((pc["ch"], s, e, int(z["n_all"][j]), int(z["n_yp"][j]), int(z["n_vc"][j]), int(m.sum()), S_overlap(pc["ch"], s, e)))
        binsites.append((dY[m].astype(int), np.where(arch[m] == 2, 1.0, 0.5), hc[m], sIn[m]))
nbins = len(bins)
ch_ = np.array([b[0] for b in bins]); st = np.array([b[1] for b in bins]); en = np.array([b[2] for b in bins])
n_all = np.array([b[3] for b in bins], float); n_yp = np.array([b[4] for b in bins], float); n_vc = np.array([b[5] for b in bins], float)
n_vd = np.array([b[6] for b in bins], float); sov = np.array([b[7] for b in bins], float); L = (en - st).astype(float)
cmrate = np.array([(cm_at(c, e) - cm_at(c, s)) / ((e - s) / 1e6) for c, s, e in zip(ch_, st, en)])
# per-bin projected CSFS (all sites / S-only sites / hi-conf AA)
def csfs_of(dY, w): return (w[:, None] * P[dY]).sum(0) if len(dY) else np.zeros(NP + 1)
C_all = np.array([csfs_of(d, w) for d, w, h, si in binsites])
C_S = np.array([csfs_of(d[si], w[si]) for d, w, h, si in binsites])
C_hc = np.array([csfs_of(d[h], w[h]) for d, w, h, si in binsites])
C_Shc = np.array([csfs_of(d[si & h], w[si & h]) for d, w, h, si in binsites])
order = np.lexsort((st, np.array([int(c) for c in ch_]))); 
ch_, st, en, n_all, n_yp, n_vc, n_vd, sov, L, cmrate = [x[order] for x in (ch_, st, en, n_all, n_yp, n_vc, n_vd, sov, L, cmrate)]
C_all, C_S, C_hc, C_Shc = C_all[order], C_S[order], C_hc[order], C_Shc[order]
x = np.arange(NP + 1) / NP; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def exc(c): return c[HI].mean() / c[MID].mean()
# ---- S segments as bin runs; covariates per unit
cls_of = {}
for c, s, e in sets["F"]: pass
pool_ok = (sov == 0)
# exclude bins within 10 kb of S
nearS = np.zeros(nbins, bool)
for i in range(nbins):
    a = Sd.get(ch_[i])
    if a is not None:
        nearS[i] = bool(((a[:, 0] < en[i] + 10000) & (a[:, 1] > st[i] - 10000)).any())
pool_ok &= ~nearS
inF = np.zeros(nbins, bool)
for c, s, e in sets["F"]:
    m = (ch_ == c[3:]) & (st < e) & (en > s); inF |= m
units = []
for c, s, e in S:
    m = np.nonzero((ch_ == c[3:]) & (st < e) & (en > s))[0]
    if len(m) == 0: continue
    if np.any(np.diff(m) != 1): continue
    units.append((m[0], len(m), e - s))
print("S units with data", len(units), "of", len(S))
def cov(i0, n):
    sl = slice(i0, i0 + n); l = L[sl].sum(); vc = n_vc[sl].sum()
    return np.array([np.log((cmrate[sl] * L[sl]).sum() / l + 0.01), vc / l, np.log(n_all[sl].sum() / l * 1e3 + 1), (n_yp[sl].sum() + 1) / (vc + 1) * 1e3,
                     (n_vd[sl].sum() + 1) / (vc + 1) * 1e3])
COVN = ["log recomb cM/Mb", "Vindija-callable fraction (mappability)", "log 1000G SNPs per kb", "YRI-polymorphic SNPs per callable kb (genealogy-resolution proxy)", "Vindija-derived SNPs per callable kb"]
Ucov = np.array([cov(i0, n) for i0, n, _ in units])
# candidate control runs per run length, from the pool (contiguous, same chromosome, all pool_ok)
contig = np.r_[False, (ch_[1:] == ch_[:-1]) & (st[1:] == en[:-1])]
def cands(n, mask, maxc=3000):
    ok = mask.astype(int); cs = np.r_[0, np.cumsum(ok)]
    br = np.r_[0, np.cumsum(~contig)]   # run id changes break contiguity
    idx = np.arange(nbins - n + 1)
    good = (cs[idx + n] - cs[idx] == n) & (br[idx + n - 1] == br[idx])
    c = idx[good]
    if len(c) > maxc: c = rng.choice(c, maxc, replace=False)
    return c
K = int(os.environ.get("K", 10))
def match(tier, mask, cols):
    sd = Ucov.std(0) + 1e-9; ctrl = []
    cache = {}
    for u, (i0, n, l) in enumerate(units):
        if n not in cache:
            cc = cands(n, mask); cache[n] = (cc, np.array([cov(j, n) for j in cc]) if len(cc) else np.zeros((0, 5)))
        cc, cv = cache[n]
        if len(cc) == 0: ctrl.append([]); continue
        if cols is None: pick = rng.choice(len(cc), min(K, len(cc)), replace=False)
        else:
            d = (((cv[:, cols] - Ucov[u, cols]) / sd[cols]) ** 2).sum(1); pick = np.argsort(d)[:K]
        ctrl.append([(cc[p], n) for p in pick])
    return ctrl
tiers = {
  "M0_length_only_genomewide": (pool_ok, None),
  "M1_length+recomb+mappability+genealogy": (pool_ok, [0, 1, 2, 3]),
  "M2_M1+Vindija-sharing_density": (pool_ok, [0, 1, 2, 3, 4]),
  "L_local_flanks_length_only": (pool_ok & inF, None),
  "L1_local_flanks+M1": (pool_ok & inF, [0, 1, 2, 3]),
}
res = {"n_S_units": len(units), "S_Mb": round(sum(l for _, _, l in units) / 1e6, 2), "covariates": COVN, "tiers": {}}
NB = 2000
def unit_S(u, C): i0, n, _ = units[u]; return C[i0:i0 + n].sum(0)
US = np.array([unit_S(u, C_S) for u in range(len(units))]); UShc = np.array([unit_S(u, C_Shc) for u in range(len(units))])
res["S_excess"] = round(exc(US.sum(0)), 3); res["S_excess_hiconfAA"] = round(exc(UShc.sum(0)), 3)
bidx = rng.integers(0, len(units), (NB, len(units)))
bS = np.array([exc(US[b].sum(0)) for b in bidx])
res["S_excess_ci"] = np.percentile(bS, [2.5, 97.5]).round(3).tolist()
balance = {}
for tn, (mask, cols) in tiers.items():
    ctrl = match(tn, mask, cols)
    UC = np.array([sum((C_all[j:j + n].sum(0) for j, n in cl), np.zeros(NP + 1)) for cl in ctrl])
    UChc = np.array([sum((C_hc[j:j + n].sum(0) for j, n in cl), np.zeros(NP + 1)) for cl in ctrl])
    ccov = np.array([np.mean([cov(j, n) for j, n in cl], 0) if cl else np.full(5, np.nan) for cl in ctrl])
    bal = {COVN[k]: dict(S=round(float(np.nanmean(Ucov[:, k])), 3), ctrl=round(float(np.nanmean(ccov[:, k])), 3),
                         std_diff=round(float((np.nanmean(Ucov[:, k]) - np.nanmean(ccov[:, k])) / (Ucov[:, k].std() + 1e-9)), 3)) for k in range(5)}
    ec = exc(UC.sum(0)); bC = np.array([exc(UC[b].sum(0)) for b in bidx]); d = bS - bC
    ech = exc(UChc.sum(0)); bCh = np.array([exc(UChc[b].sum(0)) for b in bidx]); bSh = np.array([exc(UShc[b].sum(0)) for b in bidx])
    res["tiers"][tn] = dict(ctrl_excess=round(ec, 3), ctrl_ci=np.percentile(bC, [2.5, 97.5]).round(3).tolist(),
                            diff=round(res["S_excess"] - ec, 3), diff_ci=np.percentile(d, [2.5, 97.5]).round(3).tolist(),
                            p_two_sided=round(float(2 * min((d >= 0).mean(), (d <= 0).mean())), 4),
                            hiconf_diff=round(res["S_excess_hiconfAA"] - ech, 3), hiconf_diff_ci=np.percentile(bSh - bCh, [2.5, 97.5]).round(3).tolist(),
                            ctrl_mid_sites_per_bin=round(float(UC.sum(0)[MID].mean()), 1), balance=bal)
    np.save(OUT + "ctrl_spectrum_%s%s.npy" % (tn, os.environ.get("TAG", "")), UC.sum(0))
    print(tn, json.dumps({k: v for k, v in res["tiers"][tn].items() if k != "balance"}), flush=True)
    print("   balance", json.dumps(bal), flush=True)
res["S_mid_sites_per_bin"] = round(float(US.sum(0)[MID].mean()), 1)
# genome-wide pool excess (all pool bins) for reference
res["pool_excess_all"] = round(exc(C_all[pool_ok].sum(0)), 3)
# dose-response inside pool: excess by quintile of Vindija-sharing density and by recombination (does region property predict excess?)
vdens = (n_vd + 1) / (n_vc + 1) * 1e3; dr = {}
for name, v in (("Vindija_sharing_density", vdens), ("recomb_rate", cmrate), ("YRI_poly_density", (n_yp + 1) / (n_vc + 1) * 1e3), ("callable_frac", n_vc / L)):
    q = np.nanpercentile(v[pool_ok], [0, 20, 40, 60, 80, 100]); rows = []
    for a, b in zip(q[:-1], q[1:]):
        m = pool_ok & (v >= a) & (v <= b); rows.append(dict(lo=round(float(a), 3), hi=round(float(b), 3), excess=round(exc(C_all[m].sum(0)), 3), bins=int(m.sum())))
    dr[name] = rows
res["pool_quintiles"] = dr
res["S_covariates_mean"] = {COVN[k]: round(float(Ucov[:, k].mean()), 3) for k in range(5)}
json.dump(res, open(OUT + "stageB_real%s.json" % os.environ.get("TAG", ""), "w"), indent=1)
np.save(OUT + "S_spectrum.npy", US.sum(0))
print(json.dumps({k: v for k, v in res.items() if k not in ("tiers",)}, indent=1))
