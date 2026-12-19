# Stage E2: old vs young branch proxy from GEVA allele ages, then the stage E shared-vs-matched-control contrast per age stratum. UNTESTED-HYPOTHESIS WORK.
import numpy as np, pandas as pd, glob, json, os
E = "/workspace/ghost-dna/followup/stageE/results/"; E2 = "/workspace/ghost-dna/followup/stageE2/"; O = E2 + "results/"; os.makedirs(O, exist_ok=True)
cols = "id,chr,pos,ref,alt,anc,src,nconc,ndisc,mode_mut,mean_mut,med_mut,lo_mut,hi_mut,q_mut,mode_rec,mean_rec,med_rec,lo_rec,hi_rec,q_rec,mode_jnt,mean_jnt,med_jnt,lo_jnt,hi_jnt,q_jnt".split(",")
dfs = []
for c in range(1, 23):
    d = pd.read_csv(E2 + "scratch/geva/chr%d.csv.gz" % c, header=None, names=cols, skipinitialspace=True); dfs.append(d)
G = pd.concat(dfs, ignore_index=True); print("rows", len(G), G.src.value_counts().to_dict())
G["chr"] = G.chr.astype(int)
print(G[["nconc", "ndisc", "med_jnt"]].describe().round(1).T)
print("nconc quantiles", G.nconc.quantile([.1, .25, .5, .75, .9]).tolist())
G = G[G.src == "TGP"].copy()
T_OLD = 15000.0   # generations (TRACE focal time t = 15,000 generations)
G["old"] = G.med_jnt >= T_OLD; G["rare"] = G.nconc <= 3
Gb = G[["chr", "pos", "med_jnt", "nconc", "old", "rare", "med_mut", "med_rec"]]
Gb.to_parquet(O + "geva_filtered_TGP.parquet") if False else Gb.to_csv(O + "geva_filtered_TGP.csv.gz", index=False)
U = pd.read_csv(E + "S_units_confidence.tsv", sep="\t"); U["ch"] = U.chr19.str[3:].astype(int)
Z = np.load(E + "stageE_bins_hg19.npz"); cls = Z["cls"]; ch = Z["chrom"]; bs = Z["bin_start"]
Gc = {c_: gg.sort_values("pos").reset_index(drop=True) for c_, gg in G.groupby("chr")}
# pool background (P pieces) -> frequency-adjusted baseline of log10 age by log10(nconc) bin
Pm = []
for c_ in range(1, 23):
    m = (ch == str(c_)) & (cls == "P")
    if not m.any(): continue
    b = np.unique(bs[m] // 1000); gg = Gc[c_]; Pm.append(gg[np.isin((gg.pos.values - 1) // 1000, b)])
P = pd.concat(Pm); print("pool TGP variants", len(P))
edges = np.unique(np.quantile(np.log10(G.nconc.clip(lower=1)), np.linspace(0, 1, 41))); edges[0] -= 1e-6; edges[-1] += 1e-6
def fbin(n): return np.clip(np.digitize(np.log10(np.clip(n, 1, None)), edges) - 1, 0, len(edges) - 2)
P = P.assign(fb=fbin(P.nconc.values), la=np.log10(P.med_jnt.clip(lower=1))); base = P.groupby("fb").la.median().reindex(range(len(edges) - 1)).interpolate().values
for gg in Gc.values():
    gg["fb"] = fbin(gg.nconc.values); gg["res"] = np.log10(gg.med_jnt.clip(lower=1)) - base[gg.fb.values]
P["res"] = P.la - base[P.fb.values]
print("pool residual mean %.3f sd %.3f; frac res>0.5: %.3f" % (P.res.mean(), P.res.std(), (P.res > 0.5).mean()))
def unit_stats(c_, s, e):
    gg = Gc[c_]; i0 = np.searchsorted(gg.pos.values, s, "left"); i1 = np.searchsorted(gg.pos.values, e, "right"); x = gg.iloc[i0:i1]
    return dict(n_var=len(x), res_mean=float(x.res.mean()) if len(x) else np.nan, res_med=float(x.res.median()) if len(x) else np.nan, frac_old_for_freq=float((x.res > 0.5).mean()) if len(x) else np.nan,
                n_old=int((x.med_jnt >= T_OLD).sum()))
st = pd.DataFrame([unit_stats(r.ch, r.unit_s, r.unit_e) for r in U.itertuples()]); U = pd.concat([U, st], axis=1)
Sx = U[U.n_var > 0]; w = Sx.n_var
print("S variants", int(U.n_var.sum()), "weighted mean residual %.3f (pool %.3f); frac old-for-freq %.3f (pool %.3f); frac >=15000 gen %.3f (pool %.3f)" % (
    (Sx.res_mean * w).sum() / w.sum(), P.res.mean(), (Sx.frac_old_for_freq * w).sum() / w.sum(), (P.res > .5).mean(), U.n_old.sum() / U.n_var.sum(), (P.med_jnt >= T_OLD).mean()))
a_ = 20; m0 = (Sx.res_mean * w).sum() / w.sum()
U["age_score"] = (U.res_mean.fillna(0) * U.n_var + a_ * m0) / (U.n_var + a_)
U.to_csv(O + "S_units_age.tsv", sep="\t", index=False)
print(U[["post_mean", "post_minpop", "len_mean", "n_all", "n_var", "age_score", "frac_old_for_freq", "bp"]].corr(method="spearman").round(2)[["age_score", "frac_old_for_freq"]])
print("n_var per unit: median", U.n_var.median(), " units n_var>=50:", int((U.n_var >= 50).sum()))
