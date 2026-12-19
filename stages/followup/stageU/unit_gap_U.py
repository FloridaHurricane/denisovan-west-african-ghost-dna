# Stage U exploratory: does the Stage E depletion (gap) depend on how deep the TRACE carriers are at the unit? chr18-22 shared units only (44).
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU")
U = "/workspace/ghost-dna/followup/stageU/"; E = "/workspace/ghost-dna/followup/stageE/results/"
u = pd.read_csv(E + "S_units_confidence.tsv", sep="\t"); u.columns = ["ch", "s", "e", "nbin", "post_mean", "post_minpop", "len_mean", "n_all", "n_minpop", "n_YRI", "n_LWK", "post_YRI", "bp"]
z = np.load(E + "unit_spectra.npz"); US, UC = z["US"], z["UC_M1"]
R = np.load(U + "results/real_records.npz")["R"]; M = pd.read_csv(U + "results/real_meta.tsv", sep="\t", dtype={"ch": str})
HI = slice(81, 100); MID = slice(20, 81)
def exc(c): return c[HI].mean() / c[MID].mean()
rows = []
for i, r in u.iterrows():
    if r.ch not in ["chr%d" % c for c in range(18, 23)]: continue
    m = (M.ch == r.ch[3:]) & (M.cls == "S") & (M.s < r.e) & (M.e > r.s)
    ii = np.where(m.values)[0]
    if len(ii) == 0: continue
    x = R[ii]; fl = ((x[:, 3] + x[:, 4]) / 2).mean(); rows.append((i, len(ii), x[:, 2].mean() / fl, r.post_mean))
D = pd.DataFrame(rows, columns=["i", "ntract", "R", "post"]); print("units with tracts", len(D))
def gap(idx): return exc(US[idx].sum(0)) - exc(UC[idx].sum(0))
rng = np.random.default_rng(3); out = {}
for name, key in (("R", "R"), ("post", "post")):
    med = D[key].median(); lo = D.i[D[key] <= med].values; hi = D.i[D[key] > med].values
    res = {}
    for lab, ids in (("low", lo), ("high", hi), ("all", D.i.values)):
        g0 = gap(ids); b = [gap(rng.choice(ids, len(ids))) for _ in range(2000)]; res[lab] = dict(n_units=int(len(ids)), gap=float(g0), ci=np.percentile(b, [2.5, 97.5]).tolist())
    bd = [gap(rng.choice(hi, len(hi))) - gap(rng.choice(lo, len(lo))) for _ in range(2000)]; res["high_minus_low"] = [float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))]
    from scipy.stats import spearmanr
    res["spearman_R_vs_unit_pooled"] = None; out[name] = res; print(name, json.dumps(res))
json.dump(out, open(U + "results/stageU_unit_gap.json", "w"), indent=1)
