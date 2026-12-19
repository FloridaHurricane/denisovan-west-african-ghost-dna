# Stage T analysis: chr10:66.42-66.48 Mb (hg19) haplotype structure vs Altai/Vindija Neanderthal and Altai Denisovan. Untested-hypothesis framing; no data leave the box.
import sys, json, pickle
sys.path.insert(0, "/workspace/ghost-dna/followup/stageT")
from lib_T import *
from scipy.cluster.hierarchy import dendrogram
CORE = (66424000, 66484000); NM = "chr10_main"; MU_GEN = 1.25e-8; GEN = 29.0
R = region(NM, CORE); H = R["H"]; S = H.shape[0]; lab = hap_labels(NM, 66454000)
X = H.T.astype(np.float32); D = X @ (1 - X).T + (1 - X) @ X.T; np.fill_diagonal(D, 0)
Zl = linkage(squareform(D.astype(np.float64), checks=False), "average")
cl = fcluster(Zl, 40, "distance")
def adist(hs, a, sites=None):  # mean (over haps) mismatch count over sites called in archaic a  -> (mean count per called site*1000, nsites)
    g = R[a]; s = np.where(g >= 0)[0] if sites is None else sites[g[sites] >= 0]
    f = g[s] / 2.0; v = np.abs(H[s][:, hs].astype(np.float32) - f[:, None]).mean(0)
    return v, len(s)
rows = []
for c in np.unique(cl):
    m = np.where(cl == c)[0]
    if len(m) < 8: continue
    dd = {a: float(adist(m, a)[0].mean() * 1000) for a in ARCH}  # mismatches per 1000 called sites
    rows.append(dict(cluster=int(c), n=len(m), sup=dict(collections.Counter(hap_sup[m])), pop=dict(collections.Counter(hap_pop[m])), trace=dict(collections.Counter(lab[m])), d_alt=dd["alt"], d_vin=dd["vin"], d_den=dd["den"]))
for r in rows: r["sup"] = {k: int(v) for k, v in r["sup"].items()}; r["pop"] = {k: int(v) for k, v in r["pop"].items()}; r["trace"] = {k: int(v) for k, v in r["trace"].items()}
Dcl = [r["cluster"] for r in rows if r["d_den"] < 0.5 * r["d_vin"]]
Dm = np.where(np.isin(cl, Dcl))[0]; Mm = np.where(~np.isin(cl, Dcl))[0]
print("D-clade clusters", Dcl, "n haps", len(Dm), "pop split", dict(collections.Counter(hap_pop[Dm])))
res = dict(core_hg19=CORE, core_hg38=[P["regions"][NM]["b38"], None], nsites=S, arch_called={a: int((R[a] >= 0).sum()) for a in ARCH}, clusters=rows, Dclusters=Dcl, n_D=int(len(Dm)), n_M=int(len(Mm)))
# D frequency by population
pops = ["YRI", "LWK", "ESN", "MSL", "GWD", "ACB", "ASW", "PUR", "CLM", "MXL", "PEL", "CEU", "GBR", "FIN", "IBS", "TSI", "CHB", "JPT", "CHS", "CDX", "KHV", "GIH", "PJL", "BEB", "STU", "ITU"]
res["D_freq_by_pop"] = {p: [int((hap_pop[Dm] == p).sum()), int((hap_pop == p).sum())] for p in pops}
res["D_freq_by_sup"] = {s: [int((hap_sup[Dm] == s).sum()), int((hap_sup == s).sum())] for s in ("AFR", "AMR", "EUR", "EAS", "SAS")}
# TRACE labels vs D-clade
yl = (hap_pop == "YRI") | (hap_pop == "LWK")
res["trace_vs_D"] = {l: dict(total_YRI_LWK=int(((lab == l) & yl).sum()), in_D=int(((lab == l) & yl & np.isin(np.arange(len(lab)), Dm)).sum())) for l in ("DEN", "Ghost", "none")}
res["trace_vs_D_allpops"] = {l: dict(total=int((lab == l).sum()), in_D=int(((lab == l) & np.isin(np.arange(len(lab)), Dm)).sum())) for l in ("DEN", "Ghost", "NEA", "none")}
# individual level: DEN individuals carry a D hap?
denind = sorted(set(hap_id[i].split(".")[0] for i in np.where(lab == "DEN")[0]))
isD = np.zeros(len(hap_id), bool); isD[Dm] = True
res["DEN_individuals"] = {s: dict(label=[lab[idx[s + ".hap1"]], lab[idx[s + ".hap2"]]], carries_D=[bool(isD[idx[s + ".hap1"]]), bool(isD[idx[s + ".hap2"]])], dist_to_Den_per1000=[float(adist([idx[s + ".hap%d" % k]], "den")[0][0] * 1000) for k in (1, 2)]) for s in denind}
yriD = int((isD & (hap_pop == "YRI")).sum()); res["YRI_D_haps"] = yriD
# between-class and within-class distances (per kb of the 60-kb core) and rough TMRCA
def mdist(A, B):
    sub = D[np.ix_(A, B)]; 
    if A is B or len(A) == len(B) and np.all(A == B): n = len(A); return float(sub.sum() / (n * (n - 1)))
    return float(sub.mean())
L = CORE[1] - CORE[0]
dDD, dMM, dDM = mdist(Dm, Dm), mdist(Mm, Mm), float(D[np.ix_(Dm, Mm[::5])].mean())
da = {c: {a: float(adist(m, a)[0].mean()) for a in ARCH} for c, m in (("D", Dm), ("M", Mm))}
nA = {a: int((R[a] >= 0).sum()) for a in ARCH}
res["dist_counts_per_core_sites"] = dict(DD=dDD, MM=dMM, DM=dDM, sites_total=S)
res["arch_mismatch_frac_over_called_sites"] = da; res["arch_called_sites"] = nA
def tm(frac_per_bp): return frac_per_bp / (2 * MU_GEN) * GEN
# per-bp divergence approximated as (mean mismatches)/L, where mismatch counts are over human-polymorphic sites only (arch private sites invisible) -> lower bounds, comparative use
res["approx_div_per_kb_core"] = dict(DD=dDD / L * 1000, MM=dMM / L * 1000, DM=dDM / L * 1000, **{"D_" + a: da["D"][a] * nA[a] / L * 1000 for a in ARCH}, **{"M_" + a: da["M"][a] * nA[a] / L * 1000 for a in ARCH})
res["approx_tmrca_ka_if_mu_1.25e-8_gen29"] = {k: tm(v / 1000) / 1000 for k, v in res["approx_div_per_kb_core"].items()}
# diagnostic site test
fD = H[:, Dm].mean(1); fM = H[:, Mm].mean(1)
def diag_counts(mask):
    o = {}
    for a in ARCH:
        g = R[a][mask]; o[a] = dict(derived=int((g >= 1).sum()), ancestral=int((g == 0).sum()), missing=int((g < 0).sum()), het=int((g == 1).sum()))
    return o
dsite = (fD >= 0.8) & (fM <= 0.1); msite = (fM >= 0.8) & (fD <= 0.1)
res["diag_site_positions_per_10kb"] = dict(D={str(b): int(((R["pos"][dsite] >= b) & (R["pos"][dsite] < b + 10000)).sum()) for b in range(66420000, 66490000, 10000)}, M={str(b): int(((R["pos"][msite] >= b) & (R["pos"][msite] < b + 10000)).sum()) for b in range(66420000, 66490000, 10000)}, D_first_last=[int(R["pos"][dsite].min()), int(R["pos"][dsite].max())], M_first_last=[int(R["pos"][msite].min()), int(R["pos"][msite].max())])
res["diag_D_derived_sites"] = dict(n=int(dsite.sum()), arch=diag_counts(dsite)); res["diag_M_derived_sites"] = dict(n=int(msite.sum()), arch=diag_counts(msite))
# the same, frequency of those alleles in non-Africans / outside D
res["M_derived_diag_freq_in_D"] = float(fD[msite].mean()) if msite.any() else None
res["call_quality"] = {a: dict(gq_median_D_sites=float(np.median(R[a + "_gq"][dsite & (R[a] >= 0)])) if (dsite & (R[a] >= 0)).any() else None, dp_median_D_sites=float(np.median(R[a + "_dp"][dsite & (R[a] >= 0)])) if (dsite & (R[a] >= 0)).any() else None, gq_median_M_sites=float(np.median(R[a + "_gq"][msite & (R[a] >= 0)])) if (msite & (R[a] >= 0)).any() else None, dp_median_M_sites=float(np.median(R[a + "_dp"][msite & (R[a] >= 0)])) if (msite & (R[a] >= 0)).any() else None, gq_median_core=float(np.median(R[a + "_gq"][R[a] >= 0])), dp_median_core=float(np.median(R[a + "_dp"][R[a] >= 0]))) for a in ARCH}
# CpG: share of diagnostic sites at CpG
res["cpg_share"] = dict(D=float(R["cpg"][dsite].mean()) if dsite.any() else None, M=float(R["cpg"][msite].mean()) if msite.any() else None, all=float(R["cpg"].mean()))
# ---- windowed track across the whole fetched region (66.30-66.62 Mb)
z = load(NM); posA = z["pos"]; HA = unpack(z).astype(np.int8); Mn = np.random.default_rng(1).choice(Mm, 200, replace=False)
bins = np.arange(66300000, 66620001, 10000); trk = []
for b in bins[:-1]:
    k = np.where((posA >= b) & (posA < b + 10000))[0]
    row = dict(start=int(b), nsite=int(len(k)))
    for a in ARCH:
        g = z[a][k]; ok = g >= 0; row["n_" + a] = int(ok.sum())
        if ok.sum() >= 5:
            f = g[ok] / 2.0
            for nm_, hs in (("D", Dm), ("M", Mn)): row["%s_%s" % (nm_, a)] = float((np.abs(HA[k][ok][:, hs].astype(np.float32) - f[:, None]).mean(0)).mean() * ok.sum())
    nD = min(120, len(Dm)); A, B = HA[k][:, Dm[:nD]].astype(np.float32).T, HA[k][:, Mn[:120]].astype(np.float32).T
    row["D_vs_M"] = float((A @ (1 - B).T + (1 - A) @ B.T).mean())
    row["M_vs_M"] = float((B @ (1 - B).T + (1 - B) @ B.T).sum() / (120 * 119)); row["D_vs_D"] = float((A @ (1 - A).T + (1 - A) @ A.T).sum() / (nD * (nD - 1)))
    trk.append(row)
res["track_10kb"] = trk
# ---- HGDP (San, Mbuti, Biaka, Mandenka, Yoruba) assignment by diagnostic sites
xs = np.load(SC + "reg/X_10_66380000_66560000.npz", allow_pickle=True); G = json.load(open(SC + "groups.json")); samp = G["all"]
Tm = np.unpackbits(xs["T"], axis=1)[:, :158]; xp = {}
for j, p in enumerate(xs["pos"]): xp.setdefault(int(p), []).append(j)
Hh = np.full((S, 158), -1, np.int8)
for i, (p, der, ref) in enumerate(zip(R["pos"], R["der"], R["ref"])):
    der, ref = str(der), str(ref)
    for j in xp.get(int(p), []):
        r2, a2 = str(xs["ref"][j]), str(xs["alt"][j])
        if r2 != a2 and ref in (r2, a2) and der in (r2, a2):
            Hh[i] = Tm[j] if a2 == der else 1 - Tm[j]; break
cov = (Hh[:, 0] >= 0); res["hgdp_sites_matched"] = int(cov.sum())
dd_sites = np.where(dsite & cov)[0]; mm_sites = np.where(msite & cov)[0]
grp_of = {}; 
for g in ("San", "Mbuti", "Biaka", "Mandenka", "Yoruba"):
    for s in G[g]: grp_of[s] = g
hg = []
for si, s in enumerate(samp):
    for k in (0, 1): hg.append((s, grp_of.get(s), 2 * si + k))
sc = {}
for s, g, col in hg:
    hD = Hh[dd_sites, col]; hM = Hh[mm_sites, col]
    okd = hD >= 0; okm = hM >= 0
    sD = float(hD[okd].mean()) if okd.sum() else np.nan; sM = float(hM[okm].mean()) if okm.sum() else np.nan
    sc[col] = (g, sD, sM)
res["hgdp_scores"] = {g: dict(n=sum(1 for v in sc.values() if v[0] == g), D_like=sum(1 for v in sc.values() if v[0] == g and v[1] >= 0.7), mean_scoreD=float(np.nanmean([v[1] for v in sc.values() if v[0] == g])), mean_scoreM=float(np.nanmean([v[2] for v in sc.values() if v[0] == g]))) for g in ("San", "Mbuti", "Biaka", "Mandenka", "Yoruba")}
# 1000G reference scores for same sites
Dscore = H[dd_sites][:, :].mean(0); Mscore = H[mm_sites].mean(0)
res["kg_score_check"] = dict(D_hap_scoreD=float(Dscore[Dm].mean()), M_hap_scoreD=float(Dscore[Mm].mean()), n_dd_sites=int(len(dd_sites)), n_mm_sites=int(len(mm_sites)))
# ---- subset tree (common sites called in all 3 archaics and present in HGDP)
rng = np.random.default_rng(7)
sel = []; names = []; grp = []
def add(ids, g):
    for i in ids: sel.append(("kg", int(i))); names.append(hap_id[i]); grp.append(g)
den_h = np.where(lab == "DEN")[0]; gh = np.where((lab == "Ghost") & yl)[0]
add(den_h, "TRACE-DEN"); add(gh, "TRACE-Ghost")
add(rng.choice(np.setdiff1d(Dm, np.concatenate([den_h, gh])), 14, replace=False), "D-clade (unlabelled)")
for p_, n_ in (("YRI", 12), ("LWK", 8), ("ESN", 6), ("GBR", 6), ("CHB", 8), ("ITU", 8)):
    ids = np.setdiff1d(np.where((hap_pop == p_) & ~isD)[0], np.concatenate([den_h, gh])); add(rng.choice(ids, n_, replace=False), "1000G " + p_)
for g in ("San", "Mbuti", "Biaka", "Mandenka"):
    cols = [c for s_, g_, c in hg if g_ == g]; sel += [("hg", c) for c in cols[:12]]; names += ["%s.%d" % (g, c) for c in cols[:12]]; grp += ["HGDP " + g] * len(cols[:12])
common = np.where(cov & (R["alt"] >= 0 if R["alt"].dtype.kind != "U" else True))[0]
for a in ARCH: common = common[R[a][common] >= 0]
Hs = np.array([H[common, i] if t == "kg" else Hh[common, i] for t, i in sel]).astype(np.float32); keep = (Hs >= 0).all(0); common = common[keep]; Hs = Hs[:, keep]
Aall = np.array([R[a][common] / 2.0 for a in ARCH], dtype=np.float32); allm = np.vstack([Hs, Aall]); allnames = names + [ANAME[a] for a in ARCH]; allgrp = grp + ["archaic"] * 3
Dm_sub = np.abs(allm[:, None, :] - allm[None, :, :]).sum(2); np.fill_diagonal(Dm_sub, 0)
Zs = linkage(squareform(Dm_sub.astype(np.float64), checks=False), "average"); order = leaves_list(Zs)
res["tree_common_sites"] = int(len(common)); res["tree_n"] = len(allnames)
pickle.dump(dict(Z=Zs, names=allnames, grp=allgrp, M=allm, pos=R["pos"][common], Dm=Dm_sub, order=order, common=common), open(SC + "treedata.pkl", "wb"))
# nearest-neighbour summary for archaics within tree
for a, nm_ in zip(range(3), ARCH):
    ii = len(names) + a; dd_ = Dm_sub[ii, :len(names)]; o = np.argsort(dd_)[:6]; res.setdefault("nearest_to", {})[ANAME[nm_]] = [(allnames[j], allgrp[j], float(dd_[j])) for j in o]
json.dump(res, open(T + "results/stageT_chr10_locus.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
pickle.dump(dict(Dm=Dm, Mm=Mm, lab=lab, cl=cl, trk=trk, R=R), open(SC + "plotdata.pkl", "wb"))
print(json.dumps({k: v for k, v in res.items() if k not in ("track_10kb", "clusters")}, indent=0, default=lambda o: o.item() if hasattr(o, "item") else str(o))[:9000])
