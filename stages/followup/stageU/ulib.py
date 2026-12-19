# Stage U shared helpers. UNTESTED-HYPOTHESIS WORK.
import sys, os, gzip, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
U = "/workspace/ghost-dna/followup/stageU/"; SC = U + "scratch/"
L.BASE = U; L.LOG = U + "bytes_U.log"; L.LIMIT = float(os.environ.get("U_LIMIT", 0.5e9))
CHROMS = ["18", "19", "20", "21", "22"]
SIZE19 = {"18": 78077248, "19": 59128983, "20": 63025520, "21": 48129895, "22": 51304566}
def load_chain(fn, chroms):
    B = {c: [] for c in chroms}
    with gzip.open(fn, "rt") as f:
        cur = None
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain":
                cur = None
                if t[2] in B and t[2] == t[7] and t[9] == "+" and t[4] == "+": cur = t[2]; tp, qp = int(t[5]), int(t[10])
                continue
            if cur is None: continue
            sz = int(t[0]); B[cur].append((tp, qp, sz))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return {c: np.array(sorted(v)) for c, v in B.items()}
def lift(blocks, p):  # blocks keyed by source chrom (tp = source coord, qp = target coord)
    i = np.searchsorted(blocks[:, 0], p, side="right") - 1
    if i < 0: return None
    tp, qp, sz = blocks[i]
    return int(qp + p - tp) if p < tp + sz else None
