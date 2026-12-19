# Stage B: simulated inside-vs-outside contrast for TRACE-like shared tracts, with zero error and 1% / 0.6% error.
import numpy as np, glob, os, json
B = "/workspace/ghost-dna/followup/stageB/"
k = np.arange(101); x = k / 100; MID = (x >= .2) & (x <= .8); HI = (x > .8) & (x < 1)
def amat(d):
    q = 1 - d; return np.array([[q*q, 2*d*q, d*d], [d*q, q*q + d*d, d*q], [d*d, 2*d*q, q*q]])
def err(T, e1, e2): T = T @ amat(e2); return (1 - e1) * T + e1 * T[::-1, ::-1] if e1 > 0 else T
def cs(T): return 0.5 * T[:, 1] + T[:, 2]
def exc(c): return c[HI].mean() / c[MID].mean()
out = {}
for d in sorted(glob.glob(B + "simreps/*")):
    m = os.path.basename(d); fs = sorted(glob.glob(d + "/rep*.npz"))
    fs = [f for f in fs if "tmp" not in f]
    if len(fs) < 10: continue
    R = [np.load(f) for f in fs]
    row = dict(reps=len(fs))
    for sc, e1, e2 in (("E0", 0, 0), ("LIT", 0.01, 0.006)):
        ins = np.array([cs(err(r["in_any"], e1, e2)) for r in R]); al = np.array([cs(err(r["all"], e1, e2)) for r in R]); ou = al - ins
        bp_in = np.array([float(r["bp_any"]) for r in R])
        ok = ins[:, MID].sum(1) > 0
        ei = exc(ins[ok].sum(0)) if ok.any() else np.nan; eo = exc(ou.sum(0))
        rng = np.random.default_rng(1); bd = []
        for _ in range(500):
            b = rng.integers(0, len(R), len(R)); bd.append((exc(ins[b].sum(0)) if ins[b][:, MID].sum() > 0 else np.nan) - exc(ou[b].sum(0)))
        row[sc] = dict(overall=round(exc(al.sum(0)), 3), inside=round(float(ei), 3), outside=round(eo, 3), diff=round(float(ei - eo), 3),
                       diff_ci=np.nanpercentile(bd, [2.5, 97.5]).round(3).tolist(), shared_frac=round(float(bp_in.mean() / 80e6), 4))
    T0in = np.array([r["in_any"] for r in R]).sum(0); T0al = np.array([r["all"] for r in R]).sum(0)
    bpin = sum(float(r["bp_any"]) for r in R); bpal = 80e6 * len(R)
    row["vindija_derived_per_kb_inside"] = round(float(T0in[:, 1:].sum() / bpin * 1e3), 3) if bpin > 0 else None
    row["vindija_derived_per_kb_outside"] = round(float((T0al - T0in)[:, 1:].sum() / (bpal - bpin) * 1e3), 3)
    out[m] = row; print(m, json.dumps(row), flush=True)
json.dump(out, open(B + "results/stageB_sim.json", "w"), indent=1)
