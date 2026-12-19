# Stage Y part 2b: haplotype-D class metrics with the same measures as the scan, plus an ancestry-background check of the 11 Middle-Eastern D copies.
import json, numpy as np, collections
Y = "/workspace/ghost-dna/followup/stageY/"; SC = Y + "scratch/"; T0, T1 = 64664651, 64698911
hs = np.load(Y + "results/hap_scores_chr10D.npz", allow_pickle=True); score = hs["score"].astype(float); region = hs["region"]; dataset = hs["dataset"]; pop = hs["pop"]
z = np.load(SC + "reg/chr10_D.npz"); samples = json.load(open(SC + "reg/samples.json")); ns = len(samples); pos = z["pos"]; Hall = np.unpackbits(z["H"], axis=1)[:, :2 * ns].astype(np.int8)
ok = np.isin(dataset, ["1KG", "HGDP"]); isD = (score >= 0.8) & ok
afr = ((dataset == "1KG") & (region == "1KG_AFR")) | ((dataset == "HGDP") & np.isin(pop, ["San", "Mbuti"]))
ooa = ((dataset == "1KG") & np.isin(region, ["1KG_EUR", "1KG_EAS", "1KG_SAS"])) | ((dataset == "HGDP") & np.isin(pop, ["PapuanSepik", "PapuanHighlands", "Bougainville"]))
res = dict(n_D=int(isD.sum()), D_PanAfrican=[int((isD & afr).sum()), int(afr.sum())], D_OutOfAfrica=[int((isD & ooa).sum()), int(ooa.sum())])
# tract from diagnostic sites of the D class (window 64.64-64.72 Mb)
sel = (pos >= 64640000) & (pos <= 64720000); P = pos[sel]; H = Hall[sel][:, ok]; d = isD[ok]
fm = H[:, d].mean(1); fo = H[:, ~d].mean(1); dg = np.where(((fm >= 0.8) & (fo <= 0.1)) | ((fm <= 0.2) & (fo >= 0.9)))[0]; p = P[dg]; runs = []; s0 = prev = p[0]; c = 1
for x in p[1:]:
    if x - prev > 4000: runs.append((s0, prev, c)); s0 = x; c = 0
    prev = x; c += 1
runs.append((s0, prev, c)); r = max(runs, key=lambda r: r[2]); res["D_tract_from_diag_sites_hg38"] = [int(r[0]), int(r[1]), (r[1] - r[0]) / 1e3, int(r[2])]
# between-class distance per kb over tract sites
tr = (pos >= T0) & (pos <= T1); Ht = Hall[tr][:, ok].astype(np.float32); dd = isD[ok]; rng = np.random.default_rng(2)
Dm = rng.choice(np.where(dd)[0], 100, replace=False); Om = rng.choice(np.where(~dd & afr[ok])[0], 150, replace=False); On = rng.choice(np.where(~dd & ooa[ok])[0], 150, replace=False)
dist = lambda A, B: float((A.T @ (1 - B) + (1 - A).T @ B).mean())
XD, XO, XN = Ht[:, Dm], Ht[:, Om], Ht[:, On]; L = (T1 - T0) / 1e3
def within(A): n = A.shape[1]; return float((A.T @ (1 - A) + (1 - A).T @ A).sum() / (n * (n - 1)))
res["tract_distance_per_kb"] = dict(D_vs_D=within(XD) / L, D_vs_ordinaryAfrican=dist(XD, XO) / L, D_vs_ordinaryOOA=dist(XD, XN) / L, ordAfr_vs_ordAfr=within(XO) / L, ordOOA_vs_ordOOA=within(XN) / L, ordAfr_vs_ordOOA=dist(XO, XN) / L)
den = z["den"][tr]; vin = z["vin"][tr]
def amm(X, g): m = g >= 0; return float(np.abs(X[m] - (g[m] / 2.0)[:, None]).mean())
res["tract_mismatch_fraction_over_called_sites"] = dict(D_to_Den=amm(XD, den), D_to_Vin=amm(XD, vin), ordinaryAfr_to_Den=amm(XO, den), ordinaryAfr_to_Vin=amm(XO, vin), ordinaryOOA_to_Den=amm(XN, den), ordinaryOOA_to_Vin=amm(XN, vin), n_called_den=int((den >= 0).sum()), n_called_vin=int((vin >= 0).sum()))
# ---- Middle-East D copies: are they sitting on African-like backgrounds? African-private alleles (freq>=0.15 in AFR pool, <=0.002 in the other pool) outside the D tract in the 100-kb window
wind = sel & ~((pos >= T0 - 3000) & (pos <= T1 + 3000)); Hw = Hall[wind]; ok_i = np.where(ok)[0]
fa = Hw[:, afr].mean(1); fn_ = Hw[:, ooa].mean(1); af_priv = np.where((fa >= 0.2) & (fn_ <= 0.05))[0]; af_anc = np.where((fa <= 0.05) & (fn_ >= 0.3))[0]
mena = np.where((dataset == "HGDP") & (region == "MIDDLE_EAST"))[0]
def africanness(h): return float(Hw[af_priv, h].mean()) if len(af_priv) else float('nan')
def eurasianness(h): return float(Hw[af_anc, h].mean()) if len(af_anc) else float('nan')
menaD = [h for h in mena if isD[h]]; menaO = [h for h in mena if not isD[h]]; afD = [h for h in np.where(afr & isD)[0]]; afO = list(rng.choice(np.where(afr & ~isD)[0], 200, replace=False))
res["background_check"] = dict(n_afr_private_sites_outside_tract=int(len(af_priv)), mean_afr_private_allele_fraction=dict(MiddleEast_D=float(np.mean([africanness(h) for h in menaD])), MiddleEast_nonD=float(np.mean([africanness(h) for h in menaO])), African_D=float(np.mean([africanness(h) for h in afD])), African_nonD=float(np.mean([africanness(h) for h in afO]))), per_MiddleEast_D_hap=[dict(pop=str(pop[h]), score_afr_private=africanness(h)) for h in menaD], n_menaD=len(menaD), n_mena=len(mena))
# extent of the African-like segment around each Middle-East D copy: run of African-private-allele-carrying sites
res["background_check"]["n_eurasian_enriched_sites"] = int(len(af_anc)); res["background_check"]["mean_eurasian_enriched_allele_fraction"] = dict(MiddleEast_D=float(np.mean([eurasianness(h) for h in menaD])), MiddleEast_nonD=float(np.mean([eurasianness(h) for h in menaO])), African_D=float(np.mean([eurasianness(h) for h in afD])), African_nonD=float(np.mean([eurasianness(h) for h in afO])))
res["background_check"]["MiddleEast_nonD_max"] = float(max(africanness(h) for h in menaO)); res["background_check"]["MiddleEast_nonD_p99"] = float(np.percentile([africanness(h) for h in menaO], 99))
for k in ("ordAfr_vs_ordAfr",): pass
json.dump(res, open(Y + "results/stageY_D_class_metrics.json", "w"), indent=1); print(json.dumps(res, indent=1)[:3500])
