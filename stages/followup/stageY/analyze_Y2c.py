# Stage Y part 2c: Middle-East D copies. (a) individuals, (b) nearest-neighbour ancestry of the flanking background, (c) distance to African D copies.
import json, numpy as np, collections
Y = "/workspace/ghost-dna/followup/stageY/"; SC = Y + "scratch/"; T0, T1 = 64664651, 64698911
hs = np.load(Y + "results/hap_scores_chr10D.npz", allow_pickle=True); score = hs["score"].astype(float); region = hs["region"]; dataset = hs["dataset"]; pop = hs["pop"]
z = np.load(SC + "reg/chr10_D.npz"); samples = json.load(open(SC + "reg/samples.json")); ns = len(samples); pos = z["pos"]; Hall = np.unpackbits(z["H"], axis=1)[:, :2 * ns].astype(np.float32)
ok = np.isin(dataset, ["1KG", "HGDP"]); isD = (score >= 0.8) & ok
afr = ok & (((dataset == "1KG") & (region == "1KG_AFR")) | ((dataset == "HGDP") & (region == "AFRICA")))
mena = np.where((dataset == "HGDP") & (region == "MIDDLE_EAST"))[0]; menaD = [h for h in mena if isD[h]]
ind = collections.Counter((pop[h], h // 2) for h in menaD); print("MENA D individuals:", len(set(h // 2 for h in menaD)), "copies", len(menaD), dict(collections.Counter(pop[h] for h in menaD)))
# relatives? distance among the carriers over the whole window (identical flanks suggest relatives)
cand = np.where(ok)[0]; res = {}
def nn_stats(sites, label):
    X = Hall[sites][:, cand].T; Xq = Hall[sites][:, menaD].T; D = Xq @ (1 - X).T + (1 - Xq) @ X.T
    out = []
    for i, h in enumerate(menaD):
        d = D[i].copy(); d[np.where(cand == h)[0]] = 1e9; d[np.where(cand == (h ^ 1))[0]] = 1e9; o = np.argsort(d)[:10]; nb = cand[o]
        out.append((str(pop[h]), float(d[o[0]]), int(afr[nb].sum()), collections.Counter(region[nb]).most_common(2)))
    return out
left = (pos < T0 - 1000) & (pos >= 64640000); right = (pos > T1 + 1000) & (pos <= 64720000)
for lab, s in (("left_flank", left), ("right_flank", right)):
    o = nn_stats(s, lab); res[lab] = dict(n_sites=int(s.sum()), n_menaD=len(o), nn10_african_fraction_mean=float(np.mean([x[2] for x in o]) / 10), per=[(x[0], x[1], x[2]) for x in o]); print(lab, "sites", int(s.sum()), "mean African share of 10 nearest haps %.2f" % res[lab]["nn10_african_fraction_mean"], [(x[0][:3], x[2]) for x in o])
# baseline: random Middle-Eastern non-D haps and Eurasian-background haplotypes
rng = np.random.default_rng(5); menaO = list(rng.choice([h for h in mena if not isD[h]], 60, replace=False))
for lab, s in (("left_flank", left), ("right_flank", right)):
    X = Hall[s][:, cand].T; Xq = Hall[s][:, menaO].T; D = Xq @ (1 - X).T + (1 - Xq) @ X.T; sh = []
    for i, h in enumerate(menaO):
        d = D[i].copy(); d[np.where(cand == h)[0]] = 1e9; d[np.where(cand == (h ^ 1))[0]] = 1e9; sh.append(afr[cand[np.argsort(d)[:10]]].sum() / 10)
    res[lab]["baseline_MiddleEast_nonD_african_share"] = float(np.mean(sh)); print(lab, "baseline MENA non-D African share of 10 nearest %.3f" % np.mean(sh))
# African-D vs MENA-D distance in tract
tr = (pos >= T0) & (pos <= T1); afD = np.where(afr & isD)[0]; Xa = Hall[tr][:, afD].T; Xm = Hall[tr][:, menaD].T
dM = (Xm @ (1 - Xa).T + (1 - Xm) @ Xa.T); dA = (Xa @ (1 - Xa).T + (1 - Xa) @ Xa.T); L = (T1 - T0) / 1e3
res["tract_distance_per_kb"] = dict(MENA_D_to_African_D=float(dM.mean() / L), African_D_to_African_D=float(dA.sum() / (len(afD) * (len(afD) - 1)) / L), MENA_D_nearest_African_D_min=float(dM.min(1).mean() / L))
print(res["tract_distance_per_kb"])
json.dump(res, open(Y + "results/stageY_MiddleEast_D.json", "w"), indent=1)
