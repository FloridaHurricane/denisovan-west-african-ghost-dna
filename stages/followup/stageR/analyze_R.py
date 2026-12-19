# Stage R part 2 analysis (UNTESTED HYPOTHESIS): how concentrated is the Vindija-minus-Denisova signal across Africa-private windows in single-ghost-group simulations?
# For each configuration: pool deep (>= own median d_XY/pi) Africa-private (minor-clade non-African freq < 1%) windows; draw 4,000 random subsets of 150 and 87 windows;
# per subset: dA, share of positive contribution in the top 10 windows, breakdown k (top windows dropped, in contribution order, until dA <= 0; only when dA > 0).
import json, glob, numpy as np
R = "/workspace/ghost-dna/followup/stageR/"; OBS = {150: dict(dA=0.263, share=0.626, k=12, panel="Yoruba"), 87: dict(dA=0.246, share=0.829, k=10, panel="San+Mbuti")}
def stats(V, D):
    ov, iv = V[:, 0], V[:, 1]; od, id_ = D[:, 0], D[:, 1]; Ov, Iv, Od, Id = ov.sum(), iv.sum(), od.sum(), id_.sum()
    Av = (Ov - Iv) / (Ov + Iv); Ad = (Od - Id) / (Od + Id); dA = Av - Ad
    c = ((ov - iv) - Av * (ov + iv)) / (Ov + Iv) - ((od - id_) - Ad * (od + id_)) / (Od + Id)
    pos = c[c > 0]; share = np.sort(pos)[::-1][:10].sum() / pos.sum() if pos.sum() > 0 else np.nan
    k = None
    if dA > 0:
        o = np.argsort(-c); cOv = np.cumsum(ov[o]); cIv = np.cumsum(iv[o]); cOd = np.cumsum(od[o]); cId = np.cumsum(id_[o])
        a = ((Ov - cOv) - (Iv - cIv)) / np.maximum((Ov - cOv) + (Iv - cIv), 1) - ((Od - cOd) - (Id - cId)) / np.maximum((Od - cOd) + (Id - cId), 1)
        hit = np.nonzero(a <= 0)[0]; k = int(hit[0] + 1) if len(hit) else len(c)
    return dA, share, k
cfgs = sorted({f.split("/")[-1].rsplit("_", 1)[0] for f in glob.glob(R + "scratch/sim/*.json")}); out = {}; rng = np.random.default_rng(20261217)
for cf in cfgs:
    fs = sorted(glob.glob(R + "scratch/sim/%s_*.json" % cf)); D = [json.load(open(f)) for f in fs]; pig = sum(d["pi_sum"] for d in D) / sum(d["bp"] for d in D)
    rows = [x for d in D for x in d["rows"]]; thr = np.percentile([x["dxy"] / pig for x in rows], 50)
    pv = [x for x in rows if x["dxy"] / pig >= thr and x["mn"] < 0.01]
    V = np.array([[x["vin"]["N_out"], x["vin"]["N_in"]] for x in pv], float); Dd = np.array([[x["den"]["N_out"], x["den"]["N_in"]] for x in pv], float)
    o = dict(chunks=len(fs), pool=len(pv), pooled_dA=float(stats(V, Dd)[0]))
    for n in (150, 87):
        S = [stats(V[idx], Dd[idx]) for idx in (rng.choice(len(pv), n, replace=False) for _ in range(4000))]
        dA = np.array([s[0] for s in S]); sh = np.array([s[1] for s in S]); kk = np.array([s[2] if s[2] is not None else -1 for s in S]); ob = OBS[n]
        big = dA >= 0.20; pos = dA > 0
        o[n] = dict(sd_dA=float(dA.std()), p_dA_ge_obs=float(np.mean(dA >= ob["dA"])), share_median=float(np.nanmedian(sh)), p_share_ge_obs=float(np.nanmean(sh >= ob["share"])),
                    share_median_given_dA_ge_0p20=float(np.nanmedian(sh[big])) if big.any() else None, p_share_ge_obs_given_dA_ge_0p20=float(np.nanmean(sh[big] >= ob["share"])) if big.any() else None, n_dA_ge_0p20=int(big.sum()),
                    k_quantiles_given_pos=[float(x) for x in np.percentile(kk[pos], [5, 25, 50, 75, 95])] if pos.any() else None,
                    k_quantiles_given_dA_ge_0p20=[float(x) for x in np.percentile(kk[big], [5, 25, 50, 75, 95])] if big.any() else None,
                    p_k_le_obs_given_dA_ge_0p20=float(np.mean(kk[big] <= ob["k"])) if big.any() else None,
                    hist_k_big=np.bincount(kk[big], minlength=40)[:40].tolist() if big.any() else None, hist_share_big=np.histogram(sh[big], bins=20, range=(0, 1))[0].tolist() if big.any() else None,
                    hist_share_all=np.histogram(sh[~np.isnan(sh)], bins=20, range=(0, 1))[0].tolist())
    out[cf] = o
json.dump(out, open(R + "results/stageR_concentration_null.json", "w"), indent=1)
for cf, o in out.items():
    print("== %s chunks %d pool %d pooled dA %+.3f" % (cf, o["chunks"], o["pool"], o["pooled_dA"]))
    for n in (150, 87):
        x = o[n]; print("  n=%d: sd(dA) %.3f P(dA>=obs) %.4f | top10 share median %.2f P(>=obs) %.3f | given dA>=0.20 (n=%d): share median %s P(share>=obs) %s, k q[5,25,50,75,95] %s P(k<=obs) %s | k given dA>0 %s" % (
            n, x["sd_dA"], x["p_dA_ge_obs"], x["share_median"], x["p_share_ge_obs"], x["n_dA_ge_0p20"], x["share_median_given_dA_ge_0p20"], x["p_share_ge_obs_given_dA_ge_0p20"], x["k_quantiles_given_dA_ge_0p20"], x["p_k_le_obs_given_dA_ge_0p20"], x["k_quantiles_given_pos"]))
