# Stage L2 helpers (UNTESTED-HYPOTHESIS WORK). San+Mbuti (36 haplotypes) as the target, chimpanzee-polarised, CpG dropped.
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import pol_I as P
LD = "/workspace/ghost-dna/followup/stageL2/"; SC = LD + "scratch/"
def clade_minor(X):
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import pdist
    lab = fcluster(linkage(pdist(X.T.astype(np.float32), "cityblock"), "average"), 2, "maxclust"); c = np.bincount(lab)[1:]; return lab == (np.argmin(c) + 1)
def region(f):
    z = np.load(f); cls = str(z["cls"]); nT = int(z["nT"]); T = np.unpackbits(z["T"], axis=1)[:, :nT]
    ok = (z["anc"] >= 0) & ~z["cpg"]; fl = (z["anc"] == 1)[ok]; T = np.where(fl[:, None], 1 - T[ok], T[ok]).astype(np.uint8)
    fn = np.where(fl, 1 - z["f_nonAfr"][ok], z["f_nonAfr"][ok]); fy = np.where(fl, 1 - z["f_YRI"][ok], z["f_YRI"][ok])
    return dict(cls=cls, ch=str(z["ch"]), beg=int(z["beg"]), end=int(z["end"]), pos=z["pos"][ok], T=T, nonafr=fn, yri=fy, fl=fl, ref=z["ref"][ok], alt=z["alt"][ok], nT=nT, file=f)
def windows(R, arch=None):
    """best deep clear-bimodal sub-window per 50-kb scan window (class X) or per TRACE unit (class S); arch = -1 everywhere unless given."""
    pos, T = R["pos"], R["T"]; k = T.sum(1); poly = (k > 0) & (k < R["nT"]); out = []; pig = [0.0, 0]
    p_, T_, n_ = pos[poly], T[poly], R["nonafr"][poly]; a_ = np.full(len(p_), -1, np.int8) if arch is None else arch[poly]
    if len(p_) < 10: return out, pig
    if R["cls"] == "X":
        p = T_.mean(1); nT = R["nT"]; pig[0] = float((2 * p * (1 - p) * nT / (nT - 1)).sum()); pig[1] = R["end"] - R["beg"]; wins = [(s, s + 50000) for s in range(R["beg"], R["end"], 50000)]
    else: wins = [(R["beg"], R["end"])]
    for a, b in wins:
        w = P.best_window(p_, T_, a_, n_, a, b)
        if w is None: continue
        mm = (p_ >= w["s0"]) & (p_ < w["s0"] + P.SUB); X = T_[mm]; lab = clade_minor(X)
        fmin = X[:, lab].mean(1); fmaj = X[:, ~lab].mean(1); dg = ((fmin >= .9) & (fmaj <= .1)) | ((fmaj >= .9) & (fmin <= .1)); md = (fmin >= .9)[dg]
        y = R["yri"][poly][mm][dg]; w["yri_minor"] = float(np.mean(np.where(md, y, 1 - y))) if dg.any() else float("nan")
        w["minor_san_share"] = float(lab[:12].sum() / max(lab.sum(), 1)); w.update(cls=R["cls"], ch=R["ch"], file=R["file"]); out.append(w)
    return out, pig
