# Stage C (real data): 2D CSFS of YRI x GBR and YRI x CHB at Vindija-derived sites, Neanderthal/Denisovan-masked using
# TRACE NEA/DEN tracts (Zhang et al. 2026) per individual, plus model fits against stageC simulations (zero error and
# 1% / 0.6% error). UNTESTED-HYPOTHESIS WORK.
import numpy as np, pandas as pd, json, glob, os, sys
from scipy.stats import hypergeom
from pyliftover import LiftOver
B = "/workspace/ghost-dna/followup/stageB/"; C = "/workspace/ghost-dna/followup/stageC/"; OUT = C + "results/"
os.makedirs(OUT, exist_ok=True)
NY = 216; PY = 20; PE = 20
lo = LiftOver(B + "scratch/hg38ToHg19.over.chain.gz")
samp = json.load(open(B + "samples_BC.json"))
sets = json.load(open(B + "sets_BC_hg19.json"))
# ---- masks: TRACE NEA + DEN tracts per individual, lifted to hg19 by endpoints
masks = {}
for pop, tab in (("GBR", "eur"), ("CHB", "eas")):
    t = pd.read_csv("/workspace/ghost-dna/overlap/trace_filtered/trace_t15000_%s.tsv.gz" % tab, sep="\t")
    t = t[t.assign_label.isin(["NEA", "DEN"])]
    t["ind"] = t.samplename.str.replace(r"\.hap\d$", "", regex=True)
    ind_idx = {s: i for i, s in enumerate(samp[pop])}
    d = {}; drop = 0; miss = set()
    for r in t.itertuples():
        if r.ind not in ind_idx: miss.add(r.ind); continue
        a = lo.convert_coordinate(r.chromosome, int(r.start)); b = lo.convert_coordinate(r.chromosome, int(r.end) - 1)
        if not a or not b or a[0][0] != r.chromosome or b[0][0] != r.chromosome: drop += 1; continue
        s, e = sorted([a[0][1], b[0][1]])
        if abs((e - s) - (r.end - r.start)) > 0.2 * (r.end - r.start): drop += 1; continue
        d.setdefault(r.chromosome[3:], []).append((s, e + 1, ind_idx[r.ind]))
    masks[pop] = {k: np.array(sorted(v)) for k, v in d.items()}
    print(pop, "mask tracts", sum(len(v) for v in d.values()), "dropped", drop, "inds not in 1000G panel", len(miss), flush=True)
def site_mask(pop, ch, pos, nind):
    M = np.zeros((len(pos), nind), bool); a = masks[pop].get(ch)
    if a is None or len(pos) == 0: return M
    for s, e, i in a:
        lo_, hi_ = np.searchsorted(pos, [s, e]);
        if hi_ > lo_: M[lo_:hi_, i] = True
    return M
PYm = np.array([hypergeom(NY, k, PY).pmf(np.arange(PY + 1)) for k in range(NY + 1)])
_hp = {}
def hp(n, k):
    if (n, k) not in _hp: _hp[(n, k)] = hypergeom(n, k, PE).pmf(np.arange(PE + 1))
    return _hp[(n, k)]
Rd = {}
for c_, s, e in sets["R"]: Rd.setdefault(c_[3:], []).append((s, e))
pieces = sorted(glob.glob(B + "scratch/reg/*.npz"))
per_piece = []   # (is_random, {key: 21x21})
mstat = {"GBR": [], "CHB": []}
for f in pieces:
    z = np.load(f); ch, beg, end = os.path.basename(f)[:-4].split("_"); beg = int(beg); end = int(end)
    isR = any(s < end and e > beg for s, e in Rd.get(ch, []))
    if len(z["pos"]) == 0: per_piece.append((isR, None)); continue
    pos = z["pos"]; w = np.where(z["arch"] == 2, 1.0, 0.5); py = PYm[z["dYRI"].astype(int)]
    tabs = {}
    for pop in ("GBR", "CHB"):
        g = z["g" + pop].astype(np.int16); nind = g.shape[1]
        M = site_mask(pop, ch, pos, nind); mstat[pop].append(M.mean())
        for mk, MM in (("masked", M), ("raw", np.zeros_like(M))):
            keep = ~MM; n = 2 * keep.sum(1); k = (g * keep).sum(1)
            pe = np.array([hp(int(a), int(b)) for a, b in zip(n, k)])
            tabs["%s_%s" % (pop, mk)] = np.einsum("s,si,sj->ij", w, py, pe)
    per_piece.append((isR, tabs))
print("pieces", len(per_piece), "mask fraction GBR %.4f CHB %.4f" % (np.mean(mstat["GBR"]), np.mean(mstat["CHB"])), flush=True)
keys = ["GBR_masked", "GBR_raw", "CHB_masked", "CHB_raw"]
def total(sel):
    return {k: sum(t[k] for r, t in per_piece if t is not None and sel(r)) for k in keys}
real_R = total(lambda r: r); real_all = total(lambda r: True)
np.savez(OUT + "real_2d.npz", **{"R_" + k: v for k, v in real_R.items()}, **{"all_" + k: v for k, v in real_all.items()})
# ---- simulations: error + projection of YRI 40 -> 20
def amat(d):
    q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
P40 = np.array([hypergeom(40, k, PY).pmf(np.arange(PY + 1)) for k in range(41)])
def model_2d(T, e1, e2):
    T = T @ amat(e2)
    if e1 > 0: T = (1 - e1) * T + e1 * T[::-1, ::-1, ::-1]
    W = 0.5 * T[:, :, 1] + T[:, :, 2]            # 41 x 21
    return P40.T @ W                              # 21 x 21
mask_cells = np.ones((PY + 1, PE + 1), bool); mask_cells[0, 0] = False; mask_cells[PY, PE] = False
x = np.arange(PY + 1) / PY; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def stats2d(M):
    my = M.sum(1); me = M.sum(0)
    hiY = M[HI, :].sum(0); 
    return dict(YRI_excess=round(float(my[HI].mean() / my[MID].mean()), 3), nonAfr_excess=round(float(me[HI].mean() / me[MID].mean()), 3),
                nonAfr_mean_freq_given_YRI_high=round(float((hiY * x).sum() / hiY.sum()), 4),
                nonAfr_mean_freq_given_YRI_mid=round(float((M[MID, :].sum(0) * x).sum() / M[MID, :].sum()), 4))
sims = {}
for d in sorted(glob.glob(C + "simreps/*")):
    fs = [f for f in sorted(glob.glob(d + "/rep*.npz")) if "tmp" not in f]
    if len(fs) >= 10: sims[os.path.basename(d)] = [np.load(f) for f in fs]
res = {"n_pieces": len(per_piece), "n_random_pieces": sum(1 for r, t in per_piece if r and t is not None),
       "mask_fraction": {p: round(float(np.mean(v)), 4) for p, v in mstat.items()}, "real": {}, "fits": {}}
for k in keys:
    res["real"]["R_" + k] = stats2d(real_R[k]); res["real"]["all_" + k] = stats2d(real_all[k])
popmap = {"GBR": "CEU", "CHB": "CHB"}
rng = np.random.default_rng(5)
Rp = [t for r, t in per_piece if r and t is not None]
bidx = rng.integers(0, len(Rp), (1000, len(Rp)))
for region, real, plist in (("R", real_R, Rp),):
    for k in keys:
        pop, mk = k.split("_"); sk = "%s_%s" % (popmap[pop], mk)
        obs = real[k]
        for sc, e1, e2 in (("E0", 0, 0), ("LIT", 0.01, 0.006)):
            rows = {}; logp = {}
            for m, R in sims.items():
                M = sum(model_2d(r[sk], e1, e2) for r in R); p = M / M[mask_cells].sum()
                lp = np.log(np.where(mask_cells, p, 1)); logp[m] = lp
                rows[m] = dict(loglik=float((obs * lp)[mask_cells].sum()), **stats2d(M), reps=len(R))
            best = max(rows, key=lambda m: rows[m]["loglik"])
            for m in rows: rows[m]["dLL"] = round(rows[m]["loglik"] - rows[best]["loglik"], 1)
            # bootstrap CI of LL differences vs best (resample random pieces)
            PP = np.array([t[k][mask_cells] for t in plist])
            for m in rows:
                dl = (PP * (logp[m][mask_cells] - logp[best][mask_cells])).sum(1)
                bs = dl[bidx].sum(1); rows[m]["dLL_ci"] = np.percentile(bs, [2.5, 97.5]).round(1).tolist()
            res["fits"]["%s|%s|%s" % (region, k, sc)] = dict(best=best, models=rows, observed=stats2d(obs))
            print(region, k, sc, "best", best, {m: (v["dLL"], v["dLL_ci"]) for m, v in rows.items()}, flush=True)
json.dump(res, open(OUT + "stageC_results.json", "w"), indent=1)
print(json.dumps(res["real"], indent=1))
