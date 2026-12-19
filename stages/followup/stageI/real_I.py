# Stage I real-data driver (UNTESTED-HYPOTHESIS WORK)
import glob, json, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import pol_I as P
I = "/workspace/ghost-dna/followup/stageI/"
SD = []
if os.path.exists(I + "scratch/segdups_hg19.npz"): z = np.load(I + "scratch/segdups_hg19.npz", allow_pickle=True); SD = {c: (z["s"][z["c"] == c], z["e"][z["c"] == c]) for c in np.unique(z["c"])}
def segdup(ch, a, b):
    if not SD or ("chr" + ch) not in SD: return False
    s, e = SD["chr" + ch]; return bool(((s < b) & (e > a)).any())
rows = []; pig = [0.0, 0.0]; callrate = [0, 0]
for f in sorted(glob.glob(I + "scratch/reg/*.npz")):
    z = np.load(f, allow_pickle=True); n = int(z["pos"].shape[0]); cls = str(z["cls"]); ch = str(z["ch"]); b0, b1 = int(z["beg"]), int(z["end"])
    if n < 10: continue
    nh = int(z["nhap"]); H = np.unpackbits(z["H"], axis=1)[:, :nh]; keep = ~z["cpg"]
    pos = z["pos"][keep]; H = H[keep]; arch = z["arch"][keep]; arch = np.where(arch >= 0, 2 - arch, -1).astype(np.int8);   # fetch_I.py stored the ANCESTRAL-allele count for Vindija (derived/ancestral swap, fixed here and in fetch_I.py)
    na = np.nanmean(np.stack([z["eur"][keep], z["eas"][keep]]), 0)
    callrate[0] += int((arch >= 0).sum()); callrate[1] += len(arch)
    if cls == "X":
        p = H.mean(1); pig[0] += float((2 * p * (1 - p) * nh / (nh - 1)).sum()); pig[1] += b1 - b0
        wins = [(s, s + 50000) for s in range(b0, b1, 50000)]
    else: wins = [(b0, b1)]
    for a, b in wins:
        w = P.best_window(pos, H, arch, na, a, b)
        if w is None: continue
        mm = (pos >= w["s0"]) & (pos < w["s0"] + P.SUB); pv = P.hwe_het_excess(H[mm])
        w.update(cls=cls, ch=ch, win=[a, b], hwe_n=int((pv < 1e-4).sum()), segdup=segdup(ch, w["s0"], w["s0"] + P.SUB)); rows.append(w)
out = dict(pi_genome=pig[0] / max(pig[1], 1), scan_bp=pig[1], vindija_callrate=callrate[0] / max(callrate[1], 1), windows=rows)
json.dump(out, open(I + "results/stageI_real_windows%s.json" % os.environ.get("SUF", ""), "w"))
print("pi_genome %.2e  callrate %.3f  windows %d (S %d, X %d)" % (out["pi_genome"], out["vindija_callrate"], len(rows), sum(r["cls"] == "S" for r in rows), sum(r["cls"] == "X" for r in rows)))
