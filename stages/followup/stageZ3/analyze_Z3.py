# Stage Z3 analysis (UNTESTED-HYPOTHESIS WORK): genome-wide widening of Stage U with Mbuti / San / EUR / EAS panels. Block-level cluster bootstrap (blocks = fetched regions).
import sys, os, glob, json, gzip, numpy as np, pandas as pd
Z = "/workspace/ghost-dna/followup/stageZ3/"; SC = Z + "scratch/"; U = "/workspace/ghost-dna/followup/stageU/"; E = "/workspace/ghost-dna/followup/stageE/results/"
rng = np.random.default_rng(20261217); B = 1000
PANELS = ["YRI", "Mbuti", "San", "EUR", "EAS"]; CLS = {0: "S", 1: "P", 2: "O", 3: "N"}
rows = []; metas = []; bl = []
for bi, f in enumerate(sorted(glob.glob(SC + "out/*.npz"))):
    z = np.load(f, allow_pickle=True); R = z["R"]
    if len(R) == 0: continue
    rows.append(R); metas += [tuple(m) for m in z["meta"]]; bl += [bi] * len(R)
R = np.vstack(rows); M = pd.DataFrame(metas, columns=["ch", "s", "e", "hap", "cls", "post", "label", "hb"]); M["block"] = bl; M["ch"] = M.ch.astype(str)
M["s"] = M.s.astype(float); M["e"] = M.e.astype(float)
# de-duplicate tract records seen in overlapping pieces (keep first); controls kept
dup = (M.cls != "N") & M.duplicated(["ch", "hap", "s"], keep="first")
R = R[~dup.values]; M = M[~dup].reset_index(drop=True); print("records", len(R), "duplicates removed", int(dup.sum()))
M["ci"] = R[:, 0].astype(int); M["post"] = M.post.astype(float)
# Stage U chr18-22 (1000G phase 3 YRI) records
zu = np.load(U + "results/real_records.npz"); RU = zu["R"]; MU = pd.read_csv(U + "results/real_meta.tsv", sep="\t", dtype={"ch": str}); MU["ci"] = RU[:, 0].astype(int); MU["block"] += 100000
def post_bin(p):
    return np.where(p <= 0.97, 0, np.where(p <= 0.985, 1, 2))
def ratio_boot(num, den, blk, B=B):
    """ratio of means with block bootstrap"""
    ok = ~(np.isnan(num) | np.isnan(den)); num, den, blk = num[ok], den[ok], blk[ok]
    if len(num) < 5: return dict(n=int(len(num)), est=np.nan, lo=np.nan, hi=np.nan)
    ub, inv = np.unique(blk, return_inverse=True); Ns = np.bincount(inv, num); Ds = np.bincount(inv, den); nb = len(ub)
    W = rng.multinomial(nb, np.full(nb, 1 / nb), B).astype(float); est = Ns.sum() / Ds.sum(); bs = (W @ Ns) / (W @ Ds)
    return dict(n=int(len(num)), est=float(est), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)))
def diff_boot(a, b, B=B):
    """a,b: (num, den, blk) for two groups; bootstrap difference of ratio-of-means over the union of blocks"""
    ub = np.unique(np.r_[a[2], b[2]]); nb = len(ub); pos = {u: i for i, u in enumerate(ub)}
    def sums(g):
        ok = ~(np.isnan(g[0]) | np.isnan(g[1])); i = np.array([pos[x] for x in g[2][ok]]); return np.bincount(i, g[0][ok], nb), np.bincount(i, g[1][ok], nb)
    Na, Da = sums(a); Nb, Db = sums(b); W = rng.multinomial(nb, np.full(nb, 1 / nb), B).astype(float)
    d = (W @ Na) / (W @ Da) - (W @ Nb) / (W @ Db); e0 = Na.sum() / Da.sum() - Nb.sum() / Db.sum()
    return dict(est=float(e0), lo=float(np.percentile(d, 2.5)), hi=float(np.percentile(d, 97.5)))
def Rstat(Rm, mk, blk):  # Stage U statistic: mean d_in / mean flank
    x = Rm[mk]; return ratio_boot(x[:, 2], (x[:, 3] + x[:, 4]) / 2, blk[mk])
def grp(Rm, Mm, **kw):
    mk = np.ones(len(Rm), bool)
    if "cls" in kw: mk &= Mm.ci.values == kw["cls"]
    if "chs" in kw: mk &= Mm.ch.isin(kw["chs"]).values
    if "pb" in kw: mk &= (post_bin(Mm.post.values) == kw["pb"]) & ~np.isnan(Mm.post.values)
    return mk
out = {}
MAIN = [str(i) for i in range(1, 18)]; BR = ["21", "22"]
Rz = R; Mz = M; bz = M.block.values; bu = MU.block.values
# 1. Stage U statistic by class: chr1-17 (new), chr18-22 (Stage U, 1000G), pooled
out["R_by_class"] = {}
for c in range(4):
    mz = grp(Rz, Mz, cls=c, chs=MAIN); mu = (MU.ci.values == c)
    A = Rz[mz]; Bm = RU[mu]
    pooled = ratio_boot(np.r_[A[:, 2], Bm[:, 2]], np.r_[(A[:, 3] + A[:, 4]) / 2, (Bm[:, 3] + Bm[:, 4]) / 2], np.r_[bz[mz], bu[mu]])
    out["R_by_class"][CLS[c]] = dict(chr1_17=Rstat(Rz, mz, bz), chr18_22_stageU=Rstat(RU, mu, bu), pooled=pooled)
# 2. posterior gradient (S, and P+O)
out["R_by_post"] = {}
for name, cl in (("S", [0]), ("P+O", [1, 2])):
    d = {}
    for pb, lab in enumerate(["<=0.97", "0.98", ">=0.99"]):
        mz = np.isin(Mz.ci.values, cl) & (post_bin(Mz.post.values) == pb) & ~np.isnan(Mz.post.values) & Mz.ch.isin(MAIN).values
        mu = np.isin(MU.ci.values, cl) & (post_bin(MU.post.values) == pb) & ~np.isnan(MU.post.values)
        A = Rz[mz]; Bm = RU[mu]
        d[lab] = dict(chr1_17=Rstat(Rz, mz, bz), chr18_22_stageU=Rstat(RU, mu, bu),
                      pooled=ratio_boot(np.r_[A[:, 2], Bm[:, 2]], np.r_[(A[:, 3] + A[:, 4]) / 2, (Bm[:, 3] + Bm[:, 4]) / 2], np.r_[bz[mz], bu[mu]]))
    out["R_by_post"][name] = d
# high minus low confidence difference (S, chr1-17)
def pdiff(cl, chs, hi_bin, lo_bin):
    g = []
    for pb in (hi_bin, lo_bin):
        mz = np.isin(Mz.ci.values, cl) & (post_bin(Mz.post.values) == pb) & ~np.isnan(Mz.post.values) & Mz.ch.isin(chs).values; x = Rz[mz]; g.append((x[:, 2], (x[:, 3] + x[:, 4]) / 2, bz[mz]))
    return diff_boot(g[0], g[1])
out["post_diff_high_minus_low"] = dict(S_chr1_17=pdiff([0], MAIN, 2, 0), PO_chr1_17=pdiff([1, 2], MAIN, 2, 0))
# Spearman: R per tract vs posterior within S (chr1-17)
from scipy.stats import spearmanr
mS = (Mz.ci.values == 0) & Mz.ch.isin(MAIN).values; xs = Rz[mS]; Rt = xs[:, 2] / np.maximum((xs[:, 3] + xs[:, 4]) / 2, 1e-9)
out["spearman_R_vs_post_S"] = dict(rho=float(spearmanr(Rt, Mz.post.values[mS])[0]), n=int(mS.sum()))
# 3. bridge check chr21-22: gnomAD (this run) vs Stage U (1000G phase 3)
mu_br = MU.ch.isin(BR).values; out["bridge_chr21_22"] = {}
for c in range(4):
    out["bridge_chr21_22"][CLS[c]] = dict(gnomad_Z3=Rstat(Rz, grp(Rz, Mz, cls=c, chs=BR), bz), stageU_1000G=Rstat(RU, mu_br & (MU.ci.values == c), bu))
# 4. per-chromosome S vs N
perch = {}
for ch in MAIN + BR:
    a = Rstat(Rz, grp(Rz, Mz, cls=0, chs=[ch]), bz); n = Rstat(Rz, grp(Rz, Mz, cls=3, chs=[ch]), bz); o = Rstat(Rz, np.isin(Mz.ci.values, [1, 2]) & (Mz.ch.values == ch), bz)
    perch[ch] = dict(nS=a["n"], R_S=a["est"], nN=n["n"], R_N=n["est"], R_PO=o["est"], nPO=o["n"])
out["per_chrom"] = perch
# 5. cross-panel: the called (deeper) YRI haplotype vs each panel (tract/flank ratio); by class and S by posterior bin
def cross_R(mk, q):
    x = Rz[mk]; return ratio_boot(x[:, 38 + 4 * q], x[:, 39 + 4 * q], bz[mk])
out["cross_panel"] = {}
chm = Mz.ch.isin(MAIN).values
for qi, q in enumerate(PANELS):
    d = {}
    for c in range(4): d[CLS[c]] = cross_R(chm & (Mz.ci.values == c), qi)
    for pb, lab in enumerate(["S_lowconf", "S_mid", "S_highconf"]):
        d[lab] = cross_R(chm & (Mz.ci.values == 0) & (post_bin(Mz.post.values) == pb) & ~np.isnan(Mz.post.values), qi)
    a = Rz[chm & (Mz.ci.values == 0) & (post_bin(Mz.post.values) == 2) & ~np.isnan(Mz.post.values)]; b = Rz[chm & (Mz.ci.values == 0) & (post_bin(Mz.post.values) == 0) & ~np.isnan(Mz.post.values)]
    ia = chm & (Mz.ci.values == 0) & (post_bin(Mz.post.values) == 2) & ~np.isnan(Mz.post.values); ib = chm & (Mz.ci.values == 0) & (post_bin(Mz.post.values) == 0) & ~np.isnan(Mz.post.values)
    d["S_high_minus_low"] = diff_boot((Rz[ia][:, 38 + 4 * qi], Rz[ia][:, 39 + 4 * qi], bz[ia]), (Rz[ib][:, 38 + 4 * qi], Rz[ib][:, 39 + 4 * qi], bz[ib]))
    d["raw_divergence_per_kb_S"] = float(Rz[chm & (Mz.ci.values == 0)][:, 38 + 4 * qi].mean() * 1e3); d["raw_divergence_per_kb_N"] = float(Rz[chm & (Mz.ci.values == 3)][:, 38 + 4 * qi].mean() * 1e3)
    out["cross_panel"][q] = d
# 6. in-panel locus depth (deepest haplotype of a random 12-haplotype panel): contrast of each class against controls
out["in_panel_depth"] = {}
for qi, q in enumerate(PANELS):
    for kind, col in (("deepest_hap", 58 + 2 * qi), ("panel_avg", 59 + 2 * qi)):
        d = {}
        v = Rz[:, col]
        def grp3(cl, extra=None):
            mk = chm & np.isin(Mz.ci.values, cl)
            if extra is not None: mk &= extra
            ok = mk & ~np.isnan(v); return (v[ok], np.ones(ok.sum()), bz[ok])
        N_ = grp3([3])
        for name, cl, ex in (("S", [0], None), ("P+O", [1, 2], None), ("S_highconf", [0], (post_bin(Mz.post.values) == 2) & ~np.isnan(Mz.post.values)), ("S_lowconf", [0], (post_bin(Mz.post.values) == 0) & ~np.isnan(Mz.post.values))):
            g = grp3(cl, ex); d[name + "_minus_N"] = diff_boot(g, N_); d[name + "_mean"] = float(g[0].mean()); d[name + "_n"] = int(len(g[0]))
        d["N_mean"] = float(N_[0].mean()); out["in_panel_depth"][q + "_" + kind] = d
# 7. link to Stage E units (hg19): depth of S tracts per unit vs the unit's depletion gap
CH = {}
with gzip.open(SC + "hg38ToHg19.over.chain.gz", "rt") as f:
    cur = None
    for line in f:
        t = line.split()
        if not t: continue
        if t[0] == "chain":
            cur = t[2] if (t[2] == t[7] and t[9] == "+" and t[4] == "+" and t[2][3:] in MAIN + BR) else None
            if cur: tp, qp = int(t[5]), int(t[10])
            continue
        if cur is None: continue
        sz = int(t[0]); CH.setdefault(cur, []).append((tp, qp, sz))
        if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
CH = {k: np.array(sorted(v)) for k, v in CH.items()}
def lift(b, p):
    i = np.searchsorted(b[:, 0], p, side="right") - 1
    if i < 0: return None
    tp, qp, sz = b[i]; return int(qp + p - tp) if p < tp + sz else None
u = pd.read_csv(E + "S_units_confidence.tsv", sep="\t"); u.columns = ["ch", "s", "e", "nbin", "post_mean", "post_minpop", "len_mean", "n_all", "n_minpop", "n_YRI", "n_LWK", "post_YRI", "bp"]
zs = np.load(E + "unit_spectra.npz"); US, UC = zs["US"], zs["UC_M1"]
HI = slice(81, 100); MID = slice(20, 81)
def exc(c): return c[HI].mean() / c[MID].mean()
def gap(idx): return exc(US[idx].sum(0)) - exc(UC[idx].sum(0))
S_z = np.where((Mz.ci.values == 0))[0]; liftS = []
for i in S_z:
    ch = Mz.ch[i]; a = lift(CH["chr" + ch], int(Mz.s[i])); b = lift(CH["chr" + ch], int(Mz.e[i]) - 1)
    liftS.append((ch, a, b))
Lz = pd.DataFrame(liftS, columns=["ch", "s19", "e19"]); Lz["R"] = (Rz[S_z, 2] / np.maximum((Rz[S_z, 3] + Rz[S_z, 4]) / 2, 1e-9)); Lz["din"] = Rz[S_z, 2]; Lz["fl"] = (Rz[S_z, 3] + Rz[S_z, 4]) / 2; Lz["post"] = Mz.post.values[S_z]
sU = np.where(MU.ci.values == 0)[0]; Lu = pd.DataFrame(dict(ch=MU.ch.values[sU], s19=MU.s.values[sU], e19=MU.e.values[sU], din=RU[sU, 2], fl=(RU[sU, 3] + RU[sU, 4]) / 2, post=MU.post.values[sU]))
Lall = pd.concat([Lz.dropna(subset=["s19", "e19"])[["ch", "s19", "e19", "din", "fl", "post"]], Lu], ignore_index=True)
rowsu = []
for i, r in u.iterrows():
    c = r.ch[3:]; m = (Lall.ch == c) & (Lall.s19 < r.e) & (Lall.e19 > r.s)
    if m.sum() == 0: continue
    x = Lall[m]; rowsu.append((i, len(x), x.din.sum() / x.fl.sum(), x.post.mean(), r.post_mean, c))
D = pd.DataFrame(rowsu, columns=["i", "ntract", "R", "post", "post_unitE", "ch"]); print("Stage E units with scored carriers:", len(D), "of", len(u), "; on chr1-22")
res = {"n_units": int(len(D)), "n_units_chr1_17": int(D.ch.isin(MAIN).sum())}
for name, key in (("R", "R"), ("post", "post")):
    med = D[key].median(); lo = D.i[D[key] <= med].values; hi = D.i[D[key] > med].values; d = {}
    for lab, ids in (("low", lo), ("high", hi), ("all", D.i.values)):
        g0 = gap(ids); bs = [gap(rng.choice(ids, len(ids))) for _ in range(2000)]; d[lab] = dict(n_units=int(len(ids)), gap=float(g0), ci=np.percentile(bs, [2.5, 97.5]).tolist())
    bd = [gap(rng.choice(hi, len(hi))) - gap(rng.choice(lo, len(lo))) for _ in range(2000)]; d["high_minus_low"] = dict(est=d["high"]["gap"] - d["low"]["gap"], ci=[float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))]); res[name] = d
sr = spearmanr(D.R, D.post); res["spearman_unitR_vs_unitpost"] = [float(sr[0]), float(sr[1])]
out["stageE_link"] = res

# 8. robustness: leave out the two chromosomes that dominate S counts (8, 16); per-chromosome gradient; Stage E quartiles
sens = {}
LEAVE = [c for c in MAIN if c not in ("8", "16")]
sens["S_by_post_without_chr8_16"] = {}
for pb, lab in enumerate(["<=0.97", "0.98", ">=0.99"]):
    mk = (Mz.ci.values == 0) & Mz.ch.isin(LEAVE).values & (post_bin(Mz.post.values) == pb) & ~np.isnan(Mz.post.values); sens["S_by_post_without_chr8_16"][lab] = Rstat(Rz, mk, bz)
sens["S_high_minus_low_without_chr8_16"] = pdiff([0], LEAVE, 2, 0)
sens["S_N_without_chr8_16"] = dict(S=Rstat(Rz, grp(Rz, Mz, cls=0, chs=LEAVE), bz), N=Rstat(Rz, grp(Rz, Mz, cls=3, chs=LEAVE), bz))
gr = {}
for ch in MAIN + BR:
    h = Rstat(Rz, (Mz.ci.values == 0) & (Mz.ch.values == ch) & (post_bin(Mz.post.values) == 2) & ~np.isnan(Mz.post.values), bz); l = Rstat(Rz, (Mz.ci.values == 0) & (Mz.ch.values == ch) & (post_bin(Mz.post.values) == 0) & ~np.isnan(Mz.post.values), bz)
    gr[ch] = dict(nhigh=h["n"], R_high=h["est"], nlow=l["n"], R_low=l["est"])
ok = [c for c, v in gr.items() if v["nhigh"] >= 15 and v["nlow"] >= 15]
sens["per_chrom_gradient"] = dict(chroms_used=ok, n_chroms_high_gt_low=int(sum(gr[c]["R_high"] > gr[c]["R_low"] for c in ok)), median_diff=float(np.median([gr[c]["R_high"] - gr[c]["R_low"] for c in ok])), detail=gr)
Dq = D.copy(); Dq["q"] = pd.qcut(Dq.R, 4, labels=False)
qres = {}
for q in range(4):
    ids = Dq.i[Dq.q == q].values; g0 = gap(ids); bs = [gap(rng.choice(ids, len(ids))) for _ in range(2000)]
    qres["Q%d" % (q + 1)] = dict(n_units=int(len(ids)), R_range=[float(Dq.R[Dq.q == q].min()), float(Dq.R[Dq.q == q].max())], gap=float(g0), ci=np.percentile(bs, [2.5, 97.5]).tolist())
sens["stageE_gap_by_depth_quartile"] = qres
Dl = D[~D.ch.isin(["8", "16"])]; med = Dl.R.median(); lo = Dl.i[Dl.R <= med].values; hi = Dl.i[Dl.R > med].values
bd = [gap(rng.choice(hi, len(hi))) - gap(rng.choice(lo, len(lo))) for _ in range(2000)]
sens["stageE_without_chr8_16"] = dict(n_units=int(len(Dl)), low=float(gap(lo)), high=float(gap(hi)), high_minus_low=float(gap(hi) - gap(lo)), ci=[float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))])
# units per chromosome set: chr1-17 only
D17 = D[D.ch.isin(MAIN)]; med = D17.R.median(); lo = D17.i[D17.R <= med].values; hi = D17.i[D17.R > med].values; bd = [gap(rng.choice(hi, len(hi))) - gap(rng.choice(lo, len(lo))) for _ in range(2000)]
sens["stageE_chr1_17_only"] = dict(n_units=int(len(D17)), low=float(gap(lo)), high=float(gap(hi)), high_minus_low=float(gap(hi) - gap(lo)), ci=[float(np.percentile(bd, 2.5)), float(np.percentile(bd, 97.5))])
# rough mixture share (Stage U formula): pi = (R - R_false) / (R_ghost - R_false), R_false 1.18, R_ghost 1.65-2.13
def pi(r): return [(r - 1.18) / (g - 1.18) for g in (2.13, 1.65)]
sens["pi_rough"] = dict(S_all=pi(out["R_by_class"]["S"]["chr1_17"]["est"]), S_ge99=pi(out["R_by_post"]["S"][">=0.99"]["chr1_17"]["est"]), S_le97=pi(out["R_by_post"]["S"]["<=0.97"]["chr1_17"]["est"]))
out["robustness"] = sens
out["counts"] = dict(
    chroms_main=len(set(Mz.ch[Mz.ch.isin(MAIN)])), chroms_bridge=len(set(Mz.ch[Mz.ch.isin(BR)])), n_blocks=int(len(np.unique(bz))),
    tracts_by_class_chr1_17={CLS[c]: int(((Mz.ci == c) & chm).sum()) for c in range(4)}, tracts_by_class_bridge={CLS[c]: int(((Mz.ci == c) & Mz.ch.isin(BR)).sum()) for c in range(4)},
    S_by_post_chr1_17={lab: int(((Mz.ci == 0) & chm & (post_bin(Mz.post.values) == pb) & ~np.isnan(Mz.post.values)).sum()) for pb, lab in enumerate(["<=0.97", "0.98", ">=0.99"])},
    stageU_by_class={CLS[c]: int((MU.ci == c).sum()) for c in range(4)})
json.dump(out, open(Z + "results/stageZ3_results.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
Mz.assign(R=Rz[:, 2] / np.maximum((Rz[:, 3] + Rz[:, 4]) / 2, 1e-9)).to_csv(Z + "results/stageZ3_records_meta.tsv.gz", sep="\t", index=False)
np.save(Z + "results/stageZ3_records.npy", Rz.astype(np.float32))
print(json.dumps(out["counts"])); print("done")
