import sys, json, collections, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageT")
from common_T import *
from scipy.cluster.hierarchy import linkage, fcluster, leaves_list
from scipy.spatial.distance import squareform
ARCH = ("alt", "vin", "den"); ANAME = {"alt": "Altai Neanderthal", "vin": "Vindija Neanderthal", "den": "Altai Denisovan"}
def region(nm, core):
    z = load(nm); pos = z["pos"]; keep = (pos >= core[0]) & (pos <= core[1])
    H = unpack(z)[keep].astype(np.int8); R = dict(pos=pos[keep], H=H, der=z["der"][keep], ref=z["ref"][keep], alt=z["alt"][keep], cpg=z["cpg"][keep])
    for a in ARCH: R[a] = z[a][keep]; R[a + "_gq"] = z[a + "_gq"][keep]; R[a + "_dp"] = z[a + "_dp"][keep]
    return R
def trace_label(nm, p19):
    lab = {}
    for s in P["regions"][nm]["segs"]:
        if s["s19"] is not None and s["e19"] is not None and s["s19"] <= p19 <= s["e19"]: lab[s["hap"]] = (s["label"], s["pop"])
    return lab
def hap_labels(nm, p19):
    lab = trace_label(nm, p19); out = np.array(["none"] * len(hap_id), dtype=object)
    for h, (l, pop) in lab.items(): out[idx[h]] = l
    return out
def hamming(A, B):  # A: nA x S , B: nB x S (0/1) -> mean mismatch over S
    A = A.astype(np.float32); B = B.astype(np.float32); S = A.shape[1]
    return (A @ (1 - B).T + (1 - A) @ B.T) / S
def arch_dist(Hs, g, sites):  # Hs: haps x S derived indicator; g: archaic derived copy counts (-1 missing)
    ok = (g[sites] >= 0); f = g[sites][ok] / 2.0; X = Hs[:, sites][:, ok].astype(np.float32)
    return np.abs(X - f[None, :]).mean(1), int(ok.sum())
