# Stage N helpers (UNTESTED-HYPOTHESIS WORK): per-window site tables for the polarity statistic with Altai Neanderthal / Vindija / Denisova, plus stratified counts.
import json, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import pol_I as P
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import lib_L2 as LB
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist
N = "/workspace/ghost-dna/followup/stageN/"; SC = N + "scratch/"; HI, LO = P.HI, P.LO
def sites(pos, H, s0):
    """clade split exactly as pol_I.window; returns per-diagnostic-site arrays (kind 1 = major derived/minor ancestral, 2 = minor derived/major ancestral) or None"""
    m = (pos >= s0) & (pos < s0 + P.SUB)
    if m.sum() < 10: return None
    X = H[m].T.astype(np.float32); lab = fcluster(linkage(pdist(X, "cityblock"), "average"), 2, "maxclust"); c1 = lab == 1; c2 = ~c1
    if c1.sum() == 0 or c2.sum() == 0: return None
    mn, mj = (c1, c2) if c1.sum() <= c2.sum() else (c2, c1)
    if mn.sum() < P.MIN_MINOR: return None
    Hm = H[m]; fmin = Hm[:, mn].mean(1); fmaj = Hm[:, mj].mean(1)
    kind = np.where((fmaj >= HI) & (fmin <= LO), 1, np.where((fmin >= HI) & (fmaj <= LO), 2, 0))
    return dict(m=np.where(m)[0], kind=kind, nmin=int(mn.sum()), ndiag=int((kind > 0).sum()))
def load_san(x):
    ch, s0 = x["ch"], x["s0"]; f = SC + "arc/%s_%d.npz" % (ch, s0)
    if not os.path.exists(f): return None
    z = np.load(f); R = LB.region(SC + "reg/X_%s_%d_%d.npz" % (ch, s0 - 1, s0 + 10000)); k = R["T"].sum(1); poly = (k > 0) & (k < R["nT"]); pos = R["pos"]
    st = sites(pos[poly], R["T"][poly], s0)
    if st is None: return None
    pp = pos[poly]; fl = R["fl"][poly]; idx = st["m"][st["kind"] > 0]; kind = st["kind"][st["kind"] > 0]
    ii = np.searchsorted(z["pos"], pp[idx]); okk = (ii < len(z["pos"])); ii = np.minimum(ii, len(z["pos"]) - 1); okk &= (z["pos"][ii] == pp[idx])
    d = dict(ch=ch, s0=s0, set=x["set"], dxy=x["dxy"], kind=kind, dref=fl[idx], match=bool(st["nmin"] == x["nmin"] and st["ndiag"] == x["ndiag"]), nsite=int(len(pp)), ncalled={}, A={})
    for tg in ("alt", "vin", "den"):
        if tg + "_r" not in z: continue
        cr = z[tg + "_r"][ii]; ca = z[tg + "_a"][ii]; der = np.where(fl[idx], cr, ca); a = np.where((cr < 0) | (ca < 0) | ~okk, -1, der).astype(np.int8)
        d[tg] = dict(a=a, gq=z[tg + "_gq"][ii], dp=z[tg + "_dp"][ii]); d["ncalled"][tg] = int(z[tg + "_ncalled"])
    return d
def load_yri(w, vin_stored):
    ch, s0 = w["ch"], w["s0"]; f = SC + "yri/%s_%d.npz" % (ch, s0)
    if not os.path.exists(f): return None
    z = np.load(f); n = len(z["pos"])
    if n < 10: return None
    H = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]; k = ~z["cpg"]; pos = z["pos"][k]; H = H[k]; fl = z["flip"][k]
    st = sites(pos, H, s0)
    if st is None: return None
    sel = st["kind"] > 0; idx = st["m"][sel]; kind = st["kind"][sel]
    d = dict(ch=ch, s0=s0, set="private", dxy=w["dxy"], kind=kind, dref=fl[idx], match=bool(st["nmin"] == w["nmin"] and st["ndiag"] == w["ndiag"]), nsite=int(len(pos)), ncalled={})
    for tg in ("alt", "den"):
        d[tg] = dict(a=z[tg][k][idx].astype(np.int8), gq=z[tg + "_gq"][k][idx], dp=z[tg + "_dp"][k][idx]); d["ncalled"][tg] = int(z[tg + "_ncalled"])
    v = vin_stored.get((ch, s0))
    d["vin_cnt"] = None if v is None else dict(N_out=v["N_out"], N_in=v["N_in"], N_H=v["N_H"])
    return d
def counts(d, tg, sel=None):
    """N_out, N_in, N_H for archaic tg in window d; sel = boolean mask over the window's diagnostic sites (None = all)"""
    if tg == "vin" and "vin" not in d:
        c = d.get("vin_cnt"); return None if c is None or sel is not None else np.array([c["N_out"], c["N_in"], c["N_H"]])
    a = d[tg]["a"]; ok = a >= 0
    if sel is not None: ok = ok & sel
    V = a >= 1; VA = a == 0; k = d["kind"]
    return np.array([int((ok & V & (k == 1)).sum()), int((ok & V & (k == 2)).sum()), int((ok & VA & (k == 1)).sum())])
def AR(c):
    o, i, h = c; return (o - i) / max(o + i, 1), o / max(h, 1)
