# Stage E2: gap (shared minus matched controls) by GEVA-based branch-age strata. Reuses stage E per-unit spectra (unit_spectra.npz: US = shared, UC_M1/M2/M0 = matched controls). UNTESTED-HYPOTHESIS WORK.
import numpy as np, pandas as pd, json
E = "/workspace/ghost-dna/followup/stageE/results/"; O = "/workspace/ghost-dna/followup/stageE2/results/"
Z = np.load(E + "unit_spectra.npz"); US = Z["US"]
U = pd.read_csv(O + "S_units_age.tsv", sep="\t"); assert len(U) == len(US)
NP = 100; x = np.arange(NP + 1) / NP; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def exc(c): return c[HI].mean() / c[MID].mean() if c[MID].sum() > 0 else np.nan
NB = 2000
def contrast(idx, UC, seed=1):
    r = np.random.default_rng(seed); idx = np.asarray(idx); n = len(idx); bi = r.integers(0, n, (NB, n)); sS = US[idx]; cC = UC[idx]
    bS = np.array([exc(sS[b].sum(0)) for b in bi]); bC = np.array([exc(cC[b].sum(0)) for b in bi]); d = bS - bC; d = d[np.isfinite(d)]
    es, ec = exc(sS.sum(0)), exc(cC.sum(0))
    return dict(n_units=int(n), Mb=round(float(U.bp.values[idx].sum() / 1e6), 2), S_excess=round(es, 3), S_ci=np.percentile(bS[np.isfinite(bS)], [2.5, 97.5]).round(3).tolist(), ctrl_excess=round(ec, 3), gap=round(es - ec, 3),
                gap_ci=np.percentile(d, [2.5, 97.5]).round(3).tolist(), p_two_sided=round(float(2 * min((d >= 0).mean(), (d <= 0).mean())), 4)), d
def tert(v, k=3, w=None):
    v = np.asarray(v, float); w = U.bp.values.astype(float) if w is None else w; o = np.argsort(v); cw = np.cumsum(w[o]) / w.sum(); t = np.zeros(len(v), int)
    t[o] = np.minimum((cw * k - 1e-9).astype(int), k - 1); return t
p_oldf = 0.122
U["z_oldfreq"] = (U.frac_old_for_freq * U.n_var - p_oldf * U.n_var) / np.sqrt(np.maximum(U.n_var, 1) * p_oldf * (1 - p_oldf))
strata = {}
for var in ("age_score", "z_oldfreq"):
    t = tert(U[var].values); h = tert(U[var].values, 2)
    for k, nm in enumerate(("young", "mid", "old")): strata["%s_%s" % (var, nm)] = np.nonzero(t == k)[0]
    strata[var + "_youngerHalf"] = np.nonzero(h == 0)[0]; strata[var + "_olderHalf"] = np.nonzero(h == 1)[0]
big = (U.n_var >= 300).values
t = tert(U.age_score.values, 3, w=np.where(big, U.bp.values, 0.0)); 
for k, nm in enumerate(("young", "mid", "old")): strata["bigunits_age_%s" % nm] = np.nonzero((t == k) & big)[0]
strata["all"] = np.arange(len(U))
res = {"tiers": {}, "cutoffs": {v: [round(float(np.percentile(U[v], q)), 3) for q in (100 / 3, 200 / 3)] for v in ("age_score", "z_oldfreq")}}
boots = {}
for tn in ("M1", "M2", "M0"):
    UC = Z["UC_" + tn]; res["tiers"][tn] = {}
    for nm, idx in strata.items():
        if len(idx) < 5: continue
        c, d = contrast(idx, UC); res["tiers"][tn][nm] = c; boots[(tn, nm)] = d
def dd(a, b, tn="M1"):
    UC = Z["UC_" + tn]; ca, da = contrast(strata[a], UC, 11); cb, db = contrast(strata[b], UC, 12); z = da - db
    return dict(diff=round(ca["gap"] - cb["gap"], 3), ci=np.percentile(z, [2.5, 97.5]).round(3).tolist(), p=round(float(2 * min((z >= 0).mean(), (z <= 0).mean())), 4))
res["old_minus_young"] = {"age_score_tertile": dd("age_score_old", "age_score_young"), "age_score_half": dd("age_score_olderHalf", "age_score_youngerHalf"), "z_oldfreq_tertile": dd("z_oldfreq_old", "z_oldfreq_young"),
                          "z_oldfreq_half": dd("z_oldfreq_olderHalf", "z_oldfreq_youngerHalf"), "bigunits_tertile": dd("bigunits_age_old", "bigunits_age_young")}
# S excess by age stratum against stage-B pooled control
json.dump(res, open(O + "stageE2_age_gaps.json", "w"), indent=1, default=float)
for tn in ("M1", "M2", "M0"):
    print("==", tn)
    for nm, c in res["tiers"][tn].items(): print("%-26s n=%3d %5.1fMb S %.2f %s ctrl %.2f gap %+.2f %s p=%.3f" % (nm, c["n_units"], c["Mb"], c["S_excess"], c["S_ci"], c["ctrl_excess"], c["gap"], c["gap_ci"], c["p_two_sided"]))
print(json.dumps(res["old_minus_young"])); print(res["cutoffs"])
