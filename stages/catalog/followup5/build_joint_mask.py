#!/usr/bin/env python3
"""Build the archaic jointly callable mask (Denisova AND Vindija 33.19 FilterBed masks, hg19), lift to hg38.
UNTESTED HYPOTHESIS WORK."""
import gzip, numpy as np
from pyliftover import LiftOver
M = "maps/archmask/"
def load(fn):
    a = np.loadtxt(fn, dtype=np.int64, usecols=(1, 2))
    return a
def merge(iv):
    iv = iv[np.argsort(iv[:, 0])]
    out = []
    cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce: ce = max(ce, e)
        else: out.append((cs, ce)); cs, ce = s, e
    out.append((cs, ce))
    return np.array(out, dtype=np.int64)
def intersect(A, B):
    out = []; i = j = 0
    while i < len(A) and j < len(B):
        s = max(A[i, 0], B[j, 0]); e = min(A[i, 1], B[j, 1])
        if e > s: out.append((s, e))
        if A[i, 1] < B[j, 1]: i += 1
        else: j += 1
    return np.array(out, dtype=np.int64).reshape(-1, 2)
lo = LiftOver("maps/hg19ToHg38.over.chain.gz")
res = {}; stats = {}
for ch in map(str, range(1, 23)):
    D = merge(load(M + "Denisova_chr%s_mask.bed.gz" % ch)); V = merge(load(M + "Vindija33.19_chr%s_mask.bed.gz" % ch))
    J = intersect(D, V)
    L = []
    fail = 0
    c = "chr" + ch
    for s, e in J:
        a = lo.convert_coordinate(c, int(s)); b = lo.convert_coordinate(c, int(e) - 1)
        if not a or not b or a[0][0] != c or b[0][0] != c or a[0][2] != b[0][2]:
            fail += 1; continue
        x, y = sorted([a[0][1], b[0][1]])
        if (y + 1 - x) > 3 * (e - s) + 1000: fail += 1; continue
        L.append((x, y + 1))
    res[ch] = merge(np.array(L, dtype=np.int64))
    stats[ch] = {"joint_bp_hg19": int((J[:, 1] - J[:, 0]).sum()), "joint_bp_hg38": int((res[ch][:, 1] - res[ch][:, 0]).sum()), "lift_fail": fail, "n": len(J)}
    print(ch, stats[ch], flush=True)
np.savez_compressed("maps/archaic_joint_mask_hg38.npz", **res)
print("total joint bp hg38", sum(v["joint_bp_hg38"] for v in stats.values()))
