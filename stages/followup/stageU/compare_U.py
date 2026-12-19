# Stage U: compare real tract shapes with Stage D/F simulation expectations; compact JSON. UNTESTED-HYPOTHESIS WORK.
import sys, glob, json, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); from summ_U import *
rng = np.random.default_rng(5)
z = np.load(U + "results/real_records.npz"); R = z["R"]; M = pd.read_csv(U + "results/real_meta.tsv", sep="\t", dtype={"ch": str}); blk = M.block.values
out = dict(real={}, real_post={}, sim={}, mixture={}, note="classes: S TRACE all-six-population shared tract; P YRI-private (absent in all other populations); O other Ghost tract; N matched control segment with no TRACE call. R = mean divergence inside tract / mean divergence in the +-100 kb flanks, carrier = deeper of the individual's two haplotypes.")
def ci_boot(Rm, g, key, B=500):
    return boot(Rm, g, lambda s: s[key], B=B)
for c in range(4):
    m = R[:, 0] == c; s = summ(R[m]); g = blk[m]
    for key in ("R_means", "L_excess50_kb", "sharp_J", "dmin_rel", "frac_R_ge_1p5"): s[key + "_ci"] = ci_boot(R[m], g, key)
    out["real"][CLS[c]] = s
# differences with CIs (block bootstrap over all records)
def diff_ci(c1, c2, key, B=500):
    ug = np.unique(blk); idx = {u: np.where(blk == u)[0] for u in ug}; v = []
    for _ in range(B):
        pick = rng.choice(ug, len(ug)); ii = np.concatenate([idx[u] for u in pick]); Rr = R[ii]
        a = Rr[Rr[:, 0] == c1]; b = Rr[Rr[:, 0] == c2]
        if len(a) > 5 and len(b) > 5: v.append(summ(a)[key] - summ(b)[key])
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]
out["real_diff"] = {"S-P_R": diff_ci(0, 1, "R_means"), "S-O_R": diff_ci(0, 2, "R_means"), "P-O_R": diff_ci(1, 2, "R_means"), "S-N_R": diff_ci(0, 3, "R_means"), "P-N_R": diff_ci(1, 3, "R_means"), "S-P_Lexc": diff_ci(0, 1, "L_excess50_kb"), "S-O_Lexc": diff_ci(0, 2, "L_excess50_kb")}
# posterior strata (TRACE mean posterior of the tract)
post = R[:, 36]
def pstrata(mask, name):
    Rm = R[mask]; pm = post[mask]; g = blk[mask]; res = {}
    for lab, sel in (("<=0.97", pm <= 0.97), ("0.98", (pm > 0.97) & (pm <= 0.985)), (">=0.99", pm > 0.985)):
        if sel.sum() < 8: continue
        s = summ(Rm[sel]); res[lab] = dict(n=int(sel.sum()), R_means=s["R_means"], R_ci=ci_boot(Rm[sel], g[sel], "R_means", 300), L_excess50_kb=s["L_excess50_kb"])
    out["real_post"][name] = res
pstrata(R[:, 0] == 0, "S"); pstrata(R[:, 0] == 1, "P"); pstrata((R[:, 0] == 2), "O"); pstrata((R[:, 0] == 1) | (R[:, 0] == 2), "P+O")
# simulations
models = sorted(os.listdir(SC + "sim")); simR = {}
for m in models:
    fs = sorted(glob.glob(SC + "sim/%s/rep*.npz" % m)); recs = [np.load(f)["recs"] for f in fs]; ctl = [np.load(f)["ctl"] for f in fs]
    mb = sum(float(np.load(f)["mb"]) for f in fs); sh = sum(float(np.load(f)["shared_bp"]) for f in fs); yc = sum(float(np.load(f)["yri_called_bp"]) for f in fs)
    A = np.vstack(recs + ctl); rep = np.concatenate([np.full(len(a), i) for i, a in enumerate(recs)] + [np.full(len(b), i) for i, b in enumerate(ctl)]); simR[m] = (A, rep)
    d = dict(Mb=mb, shared_Mb=sh / 1e6, shared_frac=sh / (mb * 1e6), yri_called_bp_per_hap_per_Mb=yc / (mb * 1e6) / 100, classes={})
    for c in range(4):
        x = A[A[:, 0] == c]; gp = rep[A[:, 0] == c]
        if len(x) < 8: d["classes"][CLS[c]] = dict(n=int(len(x))); continue
        s = summ(x); s["truefrac"] = float(np.nanmean(x[:, 35]))
        if len(np.unique(gp)) > 2:
            for key in ("R_means", "L_excess50_kb", "sharp_J"): s[key + "_ci"] = boot(x, gp, lambda q, k=key: q[k], B=300)
        d["classes"][CLS[c]] = s
        if c < 3 and len(x) >= 60:  # span-tertile gradient (the simulated analogue of the TRACE posterior)
            sp = x[:, 36]; q = np.nanpercentile(sp, [33.3, 66.7]); d["classes"][CLS[c]]["span_tertiles_R"] = [float(summ(x[sp <= q[0]])["R_means"]), float(summ(x[(sp > q[0]) & (sp <= q[1])])["R_means"]), float(summ(x[sp > q[1]])["R_means"])]
    out["sim"][m] = d
# mixture: real class R and length excess as a mix of a ghost-like component G (simulated deep tracts, true-ghost >=50%) and a shallow component F
ctlR = np.vstack([simR[m][0][simR[m][0][:, 0] == 3] for m in models]); RF_ctl = summ(ctlR)["R_means"]
nb = simR["N_base"][0]; nbc = nb[nb[:, 0] < 3]; RF_nb = summ(nbc)["R_means"]; LF_nb = summ(nbc)["L_excess50_kb"]
G = {}
for m in ("A_T830_f0.01", "B_Y625f0.005_A830f0.005", "D2_A830f0.01_Y625f0.11", "D3_A830f0.005_Y625f0.2"):
    A = simR[m][0]; x = A[(A[:, 0] < 3) & (A[:, 35] >= 0.5)]; s = summ(x); G[m] = (s["R_means"], s["L_excess50_kb"])
out["mixture"]["G_components"] = {k: dict(R=v[0], Lexc=v[1]) for k, v in G.items()}; out["mixture"]["F_R_ctl"] = RF_ctl; out["mixture"]["F_R_Nbase_calls"] = RF_nb; out["mixture"]["F_Lexc_Nbase_calls"] = LF_nb
for c in range(3):
    s = out["real"][CLS[c]]; r = s["R_means"]; rlo, rhi = s["R_means_ci"]; L = s["L_excess50_kb"]; piR = []; piL = []
    for k, (RG, LG) in G.items():
        for RF in (RF_ctl, RF_nb):
            piR += [(r - RF) / (RG - RF), (rlo - RF) / (RG - RF), (rhi - RF) / (RG - RF)]
        piL.append((L - LF_nb) / (LG - LF_nb))
    out["mixture"][CLS[c]] = dict(pi_from_R_median=float(np.median(piR[0::3])), pi_from_R_range=[float(min(piR)), float(max(piR))], pi_from_Lexc_median=float(np.median(piL)), pi_from_Lexc_range=[float(min(piL)), float(max(piL))])
json.dump(out, open(U + "results/stageU_tract_shape.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
def f(v): return round(v, 3) if isinstance(v, float) else v
print("REAL"); [print(" ", k, {a: f(b) for a, b in v.items() if a in ("n", "L_excess50_kb", "R_means", "R_means_ci", "sharp_J", "frac_R_ge_1p5")}) for k, v in out["real"].items()]
print("DIFF", {k: np.round(v, 3).tolist() for k, v in out["real_diff"].items()})
print("POST", json.dumps(out["real_post"], default=lambda o: round(float(o), 3)))
print("SIMS"); [print(" ", m, "shared_frac %.4f" % d["shared_frac"], {c: (dict(n=s["n"], R=f(s.get("R_means", 0)), Rci=np.round(s.get("R_means_ci", [0, 0]), 2).tolist(), Lexc=f(s.get("L_excess50_kb", 0)), span3=np.round(s.get("span_tertiles_R", []), 2).tolist()) if "R_means" in s else s) for c, s in d["classes"].items() if c != "N"}) for m, d in out["sim"].items()]
print("MIX", json.dumps(out["mixture"], default=lambda o: round(float(o), 3)))
