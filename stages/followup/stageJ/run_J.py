# Stage J real-data hmmix run (UNTESTED-HYPOTHESIS WORK). Targets: 10 YRI + 10 GWD (Gambian, Mandinka-like) from 1000 Genomes phase 3, chr15/16/20/21.
# Outgroup A ("NA"): derived alleles seen in any of 1,006 EUR+EAS individuals (hmmix's standard non-African-outgroup logic, run in reverse: target Africans).
# Outgroup B ("NA_LWK"): EUR+EAS plus 99 LWK (East African), so pan-African variation is also removed (West-Africa-private signal).
import glob, json, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageJ"); import lib_J as LJ
J = "/workspace/ghost-dna/followup/stageJ/"; SC = J + "scratch/"; NIND = 20
CHL = {"15": 102531392, "16": 90354753, "20": 63025520, "21": 48129895}
data = {}
for ch, n in CHL.items():
    fs = sorted(glob.glob(SC + "reg/%s_*.npz" % ch), key=lambda f: int(f.split("_")[-1][:-4])); Z = [np.load(f, allow_pickle=True) for f in fs]
    pos = np.concatenate([z["pos"] for z in Z]).astype(np.int64); T = np.concatenate([np.unpackbits(z["T"], axis=1)[:, :2 * NIND] for z in Z])
    cb = np.zeros(n // 1000 + 1, bool); cb[pos // 1000] = True
    data["chr" + ch] = dict(pos=pos, T=T, oNA=np.concatenate([z["outNA"] for z in Z]), oL=np.concatenate([z["outLWK"] for z in Z]), anc=np.concatenate([z["anc"] for z in Z]), der=np.concatenate([z["der"] for z in Z]), callable=cb)
for tag in ("NA", "NA_LWK"):
    if os.path.exists(J + "results/stageJ_real_segments_%s.json" % tag): continue
    D = {c: dict(d, out=(d["oNA"] | d["oL"]) if tag == "NA_LWK" else d["oNA"]) for c, d in data.items()}
    od = SC + "hm_" + tag; LJ.write_inputs(od, D, NIND); st = LJ.run_hmmix(od, NIND, int(os.environ.get("NPROC", 3))); print(tag, st, flush=True)
    seg, par = LJ.segments(od, NIND)
    json.dump(dict(segments=seg, params=par, callable_bp={c: int(d["callable"].sum() * 1000) for c, d in data.items()}, targets=open(SC + "targets.txt").read().split()), open(J + "results/stageJ_real_segments_%s.json" % tag, "w"))
    print(tag, "segments", len(seg), flush=True)
print("FINISHED")
