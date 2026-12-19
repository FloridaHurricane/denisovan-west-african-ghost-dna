# Build stage B/C region lists (hg19) and estimate stream size from the tabix indexes. UNTESTED-HYPOTHESIS WORK.
import json, os, sys, gzip, random, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageB"); sys.path.insert(0, "/workspace/ghost-dna/checkpoint4")
import bclib as L
from build_sets_lib import merge, subtract, bp
B = L.BASE; SC = B + "scratch/"; os.makedirs(SC + "idx", exist_ok=True)
sets = json.load(open("/workspace/ghost-dna/checkpoint4/sets_hg19.json"))
S = merge(sets["S_TRACE_shared"])
FL = int(os.environ.get("FLANK", 50000))
Sx = merge([[c, max(0, s - FL), e + FL] for c, s, e in S])
F = subtract(Sx, S)
regs = json.load(open("/workspace/ghost-dna/reproduce/regions.json"))
rnd = [["chr" + c, s, s + 250000] for c, s in regs]
rnd = [r for r in rnd if not subtract([r], Sx) != [r]]   # windows not touching S +- flank
random.Random(2026).shuffle(rnd)
NR = int(os.environ.get("NRAND", 320)); R = merge(rnd[:NR])
chroms = sorted(set(c[3:] for c, s, e in Sx + R), key=int)
refs = {}
for c in chroms:
    for tag, U in (("kg", L.KG), ("vin", L.VIN)):
        t = SC + "idx/%s%s.tbi" % (tag, c)
        if not os.path.exists(t): open(t, "wb").write(gzip.decompress(L.http(U % c + ".tbi", tag="index_" + tag + c)))
        refs[(tag, c)] = L.parse_tbi(open(t, "rb").read())
def jobs_of(iv, cls, maxlen=600000):
    out = []
    for c, s, e in iv:
        x = s
        while x < e:
            y = min(e, x + 500000) if e - x > maxlen else e
            out.append([c[3:], x, y, cls]); x = y
    return out
J = jobs_of(Sx, "SF") + jobs_of(R, "R")
est = {"SF": 0, "R": 0}
for c, s, e, cls in J:
    est[cls] += sum(L.est_bytes(refs[(t, c)], c, s, e) for t in ("kg", "vin"))
json.dump(dict(S=S, F=F, R=R), open(B + "sets_BC_hg19.json", "w"))
json.dump(J, open(B + "jobs_BC.json", "w"))
summ = dict(S_bp=bp(S), S_segments=len(S), F_bp=bp(F), R_bp=bp(R), R_windows=NR, jobs=len(J), est_GB={k: round(v / 1e9, 3) for k, v in est.items()},
            used_so_far_GB=round(L.used() / 1e9, 3))
json.dump(summ, open(B + "sets_BC_summary.json", "w"), indent=1); print(json.dumps(summ, indent=1))
