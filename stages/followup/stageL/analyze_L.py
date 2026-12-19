# Stage L analysis (UNTESTED-HYPOTHESIS WORK).
# L1: YRI-defined deep windows (stage I q50 kept sub-windows; YRI haplotypes from stage K files): frequency of the minor (deep) clade in San, Mbuti, Biaka,
#     Mandenka, Yoruba-HGDP, 1KG YRI and EUR+EAS, read from clade-diagnostic sites (alleles matched by YRI frequency, as in stage G/I2).
# L2: the stage I branch-direction test re-run with San+Mbuti (18 individuals, 36 haplotypes) as the target: same pol_I.py clade split, chimp-polarised,
#     CpG dropped, Vindija missing genotypes excluded; scan 50-kb windows + TRACE units; q50 depth; Africa-private/shared by EUR+EAS frequency;
#     plus whether the minor clade is present in 1KG YRI. 1-Mb block jackknife. Same summaries on sim_L.py output.
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import pol_I as P
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL"); from sim_L import clade_minor
LD = "/workspace/ghost-dna/followup/stageL/"; SC = LD + "scratch/"; KS = "/workspace/ghost-dna/followup/stageK/scratch/"; I = "/workspace/ghost-dna/followup/stageI/"
GR = json.load(open(SC + "groups.json")); NSAN = 2 * len(GR["San"]); POPS = ("San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "YRI", "nonAfr")
fin = lambda x: x is not None and np.isfinite(x)
def stat(s):
    o = sum(x["N_out"] for x in s); i = sum(x["N_in"] for x in s); h = sum(x["N_H"] for x in s); return (o - i) / max(o + i, 1), o / max(h, 1), o, i, h
def summ(s):
    if not s: return dict(n=0)
    A, R, o, i, h = stat(s); blk = {}
    for x in s: blk.setdefault((x.get("ch", "?"), x["s0"] // 1000000), []).append(x)
    ks = list(blk); n = len(ks); se = [np.nan, np.nan]
    if n >= 3:
        J = np.array([stat([x for k2 in ks if k2 != k_ for x in blk[k2]])[:2] for k_ in ks]); se = np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0)).tolist()
    return dict(n=len(s), blocks=n, A=A, A_ci95=[A - 1.96 * se[0], A + 1.96 * se[0]], Nout_NH=R, NoutNH_ci95=[R - 1.96 * se[1], R + 1.96 * se[1]], N_out=o, N_in=i, N_H=h,
                pimin_over_dxy=float(np.median([x["pmin"] / x["dxy"] for x in s])))
regs = {}
for f in sorted(glob.glob(SC + "reg/*.npz")):
    z = np.load(f); regs.setdefault(str(z["ch"]), []).append(z)
out = dict(regions={c: len(v) for c, v in regs.items()}, n_regions=sum(len(v) for v in regs.values()), groups={k: len(v) for k, v in GR.items() if k != "all"})
# ---------------- L2: San+Mbuti target
rows = []; pig = [0.0, 0]
for ch, L in regs.items():
    for z in L:
        if str(z["cls"]) == "W": continue
        cls = str(z["cls"]); b0, b1 = int(z["beg"]), int(z["end"]); nT = int(z["nT"]); T = np.unpackbits(z["T"], axis=1)[:, :nT]
        ok = (z["anc"] >= 0) & ~z["cpg"]; fl = (z["anc"] == 1)[ok]; pos = z["pos"][ok]; T = T[ok]; T = np.where(fl[:, None], 1 - T, T).astype(np.uint8)
        v = z["vin"][ok]; arch = np.where(v >= 0, np.where(fl, 2 - v, v), -1).astype(np.int8)
        fr = {k: np.where(fl, 1 - z["f_" + k][ok], z["f_" + k][ok]) for k in POPS}
        k = T.sum(1); poly = (k > 0) & (k < nT); pos, T, arch = pos[poly], T[poly], arch[poly]; fr = {a: b[poly] for a, b in fr.items()}
        if len(pos) < 10: continue
        if cls == "X":
            p = T.mean(1); pig[0] += float((2 * p * (1 - p) * nT / (nT - 1)).sum()); pig[1] += b1 - b0; wins = [(s, s + 50000) for s in range(b0, b1, 50000)]
        else: wins = [(b0, b1)]
        for a, b in wins:
            w = P.best_window(pos, T, arch, fr["nonAfr"], a, b)
            if w is None: continue
            mm = (pos >= w["s0"]) & (pos < w["s0"] + P.SUB); X = T[mm]; lab = clade_minor(X)
            fmin = X[:, lab].mean(1); fmaj = X[:, ~lab].mean(1); dg = ((fmin >= .9) & (fmaj <= .1)) | ((fmaj >= .9) & (fmin <= .1)); md = (fmin >= .9)[dg]
            for g in ("YRI", "Yoruba", "Mandenka", "Biaka"): y = fr[g][mm][dg]; w[g.lower() + "_minor"] = float(np.mean(np.where(md, y, 1 - y))) if dg.any() else np.nan
            w["minor_san_share"] = float(lab[:NSAN].sum() / max(lab.sum(), 1)); w["san_frac_minor"] = float(lab[:NSAN].mean()); w["mbuti_frac_minor"] = float(lab[NSAN:].mean())
            w.update(cls=cls, ch=ch); rows.append(w)
PIG = pig[0] / max(pig[1], 1); out["L2_pi_target"] = PIG; out["L2_scan_bp"] = pig[1]
def classes(R, pig, q=50):
    thr = np.percentile([x["dxy"] / pig for x in R if x["cls"] == "X"], q); R = [x for x in R if x["dxy"] / pig >= thr]
    X = [x for x in R if x["cls"] == "X" and fin(x["minor_nonafr"])]
    d = {"TRACE_shared_all6": [x for x in R if x["cls"] == "S"], "scan_shared": [x for x in X if x["minor_nonafr"] >= 0.02], "scan_private": [x for x in X if x["minor_nonafr"] < 0.01]}
    d["private_absent_in_YRI"] = [x for x in d["scan_private"] if fin(x.get("yri_minor")) and x["yri_minor"] < 0.01]
    d["private_present_in_YRI"] = [x for x in d["scan_private"] if fin(x.get("yri_minor")) and x["yri_minor"] >= 0.02]
    return d
out["L2_real"] = {k: summ(v) for k, v in classes(rows, PIG).items()}
for k, v in classes(rows, PIG).items():
    if v and "yri_minor" in v[0]:
        out["L2_real"][k].update(yri_minor_median=float(np.nanmedian([x["yri_minor"] for x in v])), san_share_of_minor_median=float(np.median([x["minor_san_share"] for x in v])),
                                 frac_minor_mostly_one_pop=float(np.mean([(x["minor_san_share"] > 0.8 or x["minor_san_share"] < 0.2) for x in v])))
out["L2_real_q90"] = {k: summ(v) for k, v in classes(rows, PIG, 90).items()}
out["L2_sims"] = {}
for m in ("N_base", "A1_Ragsdale2023_merger", "COUS", "G450"):
    R = []; ps = 0; bp = 0; RY = []; psy = 0
    for f in sorted(glob.glob(SC + "sim/%s_*.json" % m)):
        d = json.load(open(f)); ps += d["pi_sum"]; bp += d["bp"]; psy += d["pi_sum_yri"]
        for x in d["rows"]: x["ch"] = os.path.basename(f); R.append(x)
        for x in d["rows_yri"]: x["ch"] = os.path.basename(f); x["cls"] = "X"; RY.append(x)
    if not R: continue
    c = classes(R, ps / bp); out["L2_sims"][m] = {k: summ(v) for k, v in c.items() if k != "TRACE_shared_all6"}
    thr = np.percentile([x["dxy"] / (psy / bp) for x in RY], 50); RY = [x for x in RY if x["dxy"] / (psy / bp) >= thr]
    for nm, s in (("YRI_deep_private", [x for x in RY if x["minor_nonafr"] < 0.01]), ("YRI_deep_shared", [x for x in RY if x["minor_nonafr"] >= 0.02])):
        t = np.array([x["target_minor"] for x in s]); y = np.array([x["fmin"] for x in s]); ok = np.isfinite(t)
        out["L2_sims"][m]["L1_" + nm] = dict(n=int(ok.sum()), target_minor_mean=float(t[ok].mean()) if ok.any() else None, yri_minor_mean=float(y[ok].mean()) if ok.any() else None,
                                             frac_target_gt_yri=float(np.mean(t[ok] > y[ok])) if ok.any() else None)
# ---------------- L1: YRI-defined deep windows -> San/Mbuti
keep = json.load(open(KS + "keep_windows.json"))["keep"]
I2 = {(w["ch"], w["s0"]): w for w in json.load(open(I + "results/stageI2_private_split_windows.json"))["windows"] if w.get("i2") == "ok"}
idx = {}
for c, L in regs.items():
    pp = np.concatenate([z["pos"] for z in L]); o = np.argsort(pp, kind="stable"); idx[c] = (pp[o], {k: np.concatenate([z["f_" + k] for z in L])[o] for k in POPS})
L1 = []
for w in keep:
    f = KS + "win/%s_%d.npz" % (w["ch"], w["s0"])
    if not os.path.exists(f) or w["ch"] not in idx: continue
    z = np.load(f); nh = int(z["nhap"]); H = np.unpackbits(z["H"], axis=1)[:, :nh]; k = ~z["cpg"]; pos = z["pos"][k]; H = H[k]
    mm = (pos >= w["s0"]) & (pos < w["s0"] + P.SUB); X = H[mm]; pp = pos[mm]
    if len(pp) < 10: continue
    lab = clade_minor(X); fmin = X[:, lab].mean(1); fmaj = X[:, ~lab].mean(1); dg = ((fmin >= .9) & (fmaj <= .1)) | ((fmaj >= .9) & (fmin <= .1))
    P_, Fz = idx[w["ch"]]; fy = X.mean(1); res = {g: [] for g in POPS}
    for j in np.where(dg)[0]:
        q = np.searchsorted(P_, pp[j])
        if q >= len(P_) or P_[q] != pp[j]: continue
        fa = Fz["YRI"][q]
        if abs(fy[j] - fa) < 0.1: o_ = False
        elif abs(fy[j] - (1 - fa)) < 0.1: o_ = True
        else: continue
        for g in POPS:
            fd = 1 - Fz[g][q] if o_ else Fz[g][q]; res[g].append(fd if fmin[j] >= .9 else 1 - fd)
    if len(res["YRI"]) < 3: continue
    r = {g: float(np.mean(v)) for g, v in res.items()}; r.update(ch=w["ch"], s0=w["s0"], cls=w["cls"], minor_nonafr=w["minor_nonafr"], dxy=w["dxy"], nsites=len(res["YRI"]), fmin_yri_stageI=w["fmin"])
    i2 = I2.get((w["ch"], w["s0"])); r["i2"] = None
    if i2 is not None:
        r["i2"] = "panAfrican" if (i2["lwk_minor"] >= 0.01 or (fin(i2["sanmbuti_minor"]) and i2["sanmbuti_minor"] >= 0.02)) else ("WestAfricaOnly" if fin(i2["sanmbuti_minor"]) and i2["sanmbuti_minor"] < 0.01 else None)
    L1.append(r)
def l1sum(s):
    if not s: return dict(n=0)
    sm = np.array([(x["San"] * len(GR["San"]) + x["Mbuti"] * len(GR["Mbuti"])) / (len(GR["San"]) + len(GR["Mbuti"])) for x in s]); y = np.array([x["YRI"] for x in s])
    o = dict(n=len(s)); o.update({g + "_mean": float(np.mean([x[g] for x in s])) for g in POPS}); o["SanMbuti_mean"] = float(sm.mean())
    o["frac_SanMbuti_gt_YRI"] = float(np.mean(sm > y)); o["ratio_SanMbuti_over_YRI"] = float(sm.mean() / max(y.mean(), 1e-9))
    rng = np.random.default_rng(3); bb = [sm[b].mean() / max(y[b].mean(), 1e-9) for b in rng.integers(0, len(s), (2000, len(s)))]; o["ratio_ci95"] = [float(np.percentile(bb, 2.5)), float(np.percentile(bb, 97.5))]
    return o
C = {"TRACE_shared_all6": [x for x in L1 if x["cls"] == "S"], "scan_shared": [x for x in L1 if x["cls"] == "X" and fin(x["minor_nonafr"]) and x["minor_nonafr"] >= 0.02],
     "scan_private": [x for x in L1 if x["cls"] == "X" and fin(x["minor_nonafr"]) and x["minor_nonafr"] < 0.01],
     "private_panAfrican": [x for x in L1 if x["i2"] == "panAfrican"], "private_WestAfricaOnly": [x for x in L1 if x["i2"] == "WestAfricaOnly"]}
dx = np.array([x["dxy"] for x in L1]); t1, t2 = np.percentile(dx, [33.3, 66.7]) if len(dx) else (0, 0)
C["deepest_tertile_all"] = [x for x in L1 if x["dxy"] >= t2]; C["shallowest_tertile_all"] = [x for x in L1 if x["dxy"] < t1]
out["L1"] = {k: l1sum(v) for k, v in C.items()}; out["L1_windows_mapped"] = len(L1); out["L1_windows_total"] = len(keep)
json.dump(out, open(LD + "results/stageL_san_mbuti.json", "w"), indent=1, default=float)
json.dump(dict(L2_rows=rows, L1_rows=L1), open(LD + "results/stageL_windows.json", "w"), default=float)
print("regions", out["n_regions"], "pi_target %.2e" % PIG, "L1 mapped", len(L1), "of", len(keep))
for k, v in out["L1"].items():
    if v["n"]: print("L1 %-24s n %3d SanMbuti %.3f YRI %.3f ratio %.2f [%.2f,%.2f] frac> %.2f | San %.3f Mbuti %.3f Biaka %.3f Mand %.3f nonAfr %.3f" % (k, v["n"], v["SanMbuti_mean"], v["YRI_mean"], v["ratio_SanMbuti_over_YRI"], *v["ratio_ci95"], v["frac_SanMbuti_gt_YRI"], v["San_mean"], v["Mbuti_mean"], v["Biaka_mean"], v["Mandenka_mean"], v["nonAfr_mean"]))
for k, v in out["L2_real"].items():
    if v["n"]: print("L2 REAL %-22s n %3d A %+.2f [%+.2f,%+.2f] out/H %.2f [%.2f,%.2f] yri_minor_med %s" % (k, v["n"], v["A"], *v["A_ci95"], v["Nout_NH"], *v["NoutNH_ci95"], v.get("yri_minor_median")))
for m, d in out["L2_sims"].items():
    for k, v in d.items():
        if k.startswith("L1_"): print("SIM %-22s %-20s n %d target_minor %.3f yri_minor %.3f frac> %.2f" % (m, k, v["n"], v["target_minor_mean"] or 0, v["yri_minor_mean"] or 0, v["frac_target_gt_yri"] or 0))
        elif v["n"]: print("SIM %-22s %-22s n %4d A %+.2f out/H %.2f" % (m, k, v["n"], v["A"], v["Nout_NH"]))
