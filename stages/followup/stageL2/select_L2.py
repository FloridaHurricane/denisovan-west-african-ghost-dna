# Stage L2 window selection from pass-1 data (no archaic needed: clade split and depth do not depend on the archaic genotypes). Estimates pass-2 bytes and applies a budget.
import sys, os, json, glob, random, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import lib_L2 as LB
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
L.LOG = LB.LD + "bytes_L2.log"
BUDGET = float(os.environ.get("PASS2_BUDGET", 0.75e9)); fin = lambda x: x is not None and np.isfinite(x)
rows = []; pig = [0.0, 0]
for f in sorted(glob.glob(LB.SC + "reg/*.npz")):
    R = LB.region(f)
    if len(R["pos"]) < 10: continue
    w, pg = LB.windows(R); rows += w; pig[0] += pg[0]; pig[1] += pg[1]
PIG = pig[0] / pig[1]; thr = float(np.percentile([x["dxy"] / PIG for x in rows if x["cls"] == "X"], 50))
for x in rows: x["depth"] = x["dxy"] / PIG; x["deep"] = bool(x["depth"] >= thr)
def cl(x):
    if x["cls"] == "S": return "TRACE"
    if not fin(x["minor_nonafr"]): return None
    return "private" if x["minor_nonafr"] < 0.01 else ("shared" if x["minor_nonafr"] >= 0.02 else None)
for x in rows: x["set"] = cl(x)
deep = [x for x in rows if x["deep"] and x["set"]]
DEN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
def est(x):
    t = 0
    for U in (L.VIN, DEN):
        tb = LB.SC + "idx/%s%s.tbi" % ("vin" if U == L.VIN else "den", x["ch"])
        if not os.path.exists(tb): open(tb, "wb").write(__import__("gzip").decompress(L.http(U % x["ch"] + ".tbi", tag="index"))); 
        t += L.est_bytes(L.parse_tbi(open(tb, "rb").read()), x["ch"], x["s0"], x["s0"] + 10000)
    return t
os.makedirs(LB.SC + "idx", exist_ok=True)
for x in deep: x["est"] = est(x)
random.Random(20261217).shuffle(deep)
order = {"private": 0, "TRACE": 1, "shared": 2}; deep.sort(key=lambda x: order[x["set"]])
cum = 0; sel = []
for x in deep:
    if cum + x["est"] > BUDGET: continue
    cum += x["est"]; sel.append(x)
cnt = lambda L_, s: sum(1 for x in L_ if x["set"] == s)
print("windows", len(rows), "pi_target %.2e thr %.3f" % (PIG, thr)); print("deep", {s: cnt(deep, s) for s in order}, "est GB all %.3f" % (sum(x["est"] for x in deep) / 1e9))
print("selected", {s: cnt(sel, s) for s in order}, "est GB %.3f" % (cum / 1e9))
json.dump(dict(pi_target=PIG, thr=thr, scan_bp=pig[1], all_rows=[{k: v for k, v in x.items() if k != "file"} | {"file": os.path.basename(x["file"])} for x in rows], selected=[{k: v for k, v in x.items() if k != "file"} | {"file": os.path.basename(x["file"])} for x in sel]), open(LB.LD + "results/stageL2_windows_selected.json", "w"), default=float)
