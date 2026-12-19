# Stage K(b): stage I polarity with the Altai Denisovan as the archaic reference (UNTESTED-HYPOTHESIS WORK).
# Same windows (stage I q50 kept 10-kb sub-windows), same clade split (pol_I.py), CpG dropped, missing Denisova genotypes (-1) excluded (called = a >= 0).
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import pol_I as P
K = "/workspace/ghost-dna/followup/stageK/"; SC = K + "scratch/"; I = "/workspace/ghost-dna/followup/stageI/"
keep = json.load(open(SC + "keep_windows.json"))["keep"]
I2 = {(w["ch"], w["s0"]): w for w in json.load(open(I + "results/stageI2_private_split_windows.json"))["windows"] if w.get("i2") == "ok"}
nan = lambda x: x is None or not np.isfinite(x)
def i2cls(w):
    if w is None: return None
    if w["lwk_minor"] >= 0.01 or (not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] >= 0.02): return "panAfrican"
    if w["lwk_minor"] < 0.01 and not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] < 0.01: return "WestAfricaOnly"
    return None
rows = []; rep = 0; nwin = 0; called = [0, 0]
for w in keep:
    f = SC + "win/%s_%d.npz" % (w["ch"], w["s0"])
    if not os.path.exists(f): continue
    z = np.load(f); n = len(z["pos"]); nwin += 1
    if n < 10: continue
    nh = int(z["nhap"]); H = np.unpackbits(z["H"], axis=1)[:, :nh]; k = ~z["cpg"]
    pos = z["pos"][k]; H = H[k]; arch = z["arch"][k].astype(np.int8); na = np.nanmean(np.stack([z["eur"][k], z["eas"][k]]), 0)
    called[0] += int((arch >= 0).sum()); called[1] += len(arch)
    d = P.window(pos, H, arch, na, w["s0"], w["s0"] + P.SUB)
    if d is None: continue
    match = d["nmin"] == w["nmin"] and d["ndiag"] == w["ndiag"]; rep += match
    rows.append(dict(ch=w["ch"], s0=w["s0"], cls=w["cls"], minor_nonafr=w["minor_nonafr"], match=bool(match), i2=i2cls(I2.get((w["ch"], w["s0"]))),
                     den={x: d[x] for x in ("N_out", "N_in", "N_H", "n_called")}, vin={x: w[x] for x in ("N_out", "N_in", "N_H", "n_called")}, pmin=d["pmin"], dxy=d["dxy"]))
def stat(s, r):
    o = sum(x[r]["N_out"] for x in s); i = sum(x[r]["N_in"] for x in s); h = sum(x[r]["N_H"] for x in s); return (o - i) / max(o + i, 1), o / max(h, 1), o, i, h
def jk(s, r):
    blk = {}
    for x in s: blk.setdefault((x["ch"], x["s0"] // 1000000), []).append(x)
    ks = list(blk); n = len(ks)
    if n < 3: return [np.nan, np.nan], n
    J = np.array([stat([x for k2 in ks if k2 != k_ for x in blk[k2]], r)[:2] for k_ in ks]); return np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0)).tolist(), n
def summ(s):
    o = dict(n=len(s))
    for r in ("den", "vin"):
        A, R, a, b, c = stat(s, r); se, nb = jk(s, r)
        o[r] = dict(A=A, A_ci95=[A - 1.96 * se[0], A + 1.96 * se[0]], Nout_NH=R, NoutNH_ci95=[R - 1.96 * se[1], R + 1.96 * se[1]], N_out=a, N_in=b, N_H=c, blocks=nb)
    return o
fin = lambda x: x is not None and np.isfinite(x)
SETS = {"TRACE_shared_all6": lambda x: x["cls"] == "S", "scan_shared": lambda x: x["cls"] == "X" and fin(x["minor_nonafr"]) and x["minor_nonafr"] >= 0.02,
        "scan_private": lambda x: x["cls"] == "X" and fin(x["minor_nonafr"]) and x["minor_nonafr"] < 0.01,
        "private_panAfrican": lambda x: x["i2"] == "panAfrican", "private_WestAfricaOnly": lambda x: x["i2"] == "WestAfricaOnly"}
out = dict(windows_fetched=nwin, windows_used=len(rows), clade_split_reproduced=rep, denisova_callrate=called[0] / max(called[1], 1), real={}, sims={})
for nm, c in SETS.items(): out["real"][nm] = summ([x for x in rows if c(x)])
# simulations: same model set as stage I + Denisovan-like sample (sim_K.py)
for m in ("N_base", "A1_Ragsdale2023_merger", "COUS", "G450"):
    R = []; ps = 0; bp = 0
    for f in sorted(glob.glob(SC + "sim/%s_*.json" % m)):
        d = json.load(open(f)); ps += d["pi_sum"]; bp += d["bp"]
        for x in d["rows"]:
            if x["vin"] is None: continue
            x["den"] = {k_: x[k_] for k_ in ("N_out", "N_in", "N_H")}; x["ch"] = os.path.basename(f); R.append(x)
    if not R: continue
    pig = ps / bp; thr = np.percentile([x["dxy"] / pig for x in R], 50); R = [x for x in R if x["dxy"] / pig >= thr]
    out["sims"][m] = {"chunks": len(glob.glob(SC + "sim/%s_*.json" % m)), "shared": summ([x for x in R if x["minor_nonafr"] >= 0.02]), "private": summ([x for x in R if x["minor_nonafr"] < 0.01])}
json.dump(out, open(K + "results/stageK_polarity_denisova.json", "w"), indent=1, default=float)
print("windows fetched %d used %d reproduced %d  den callrate %.3f" % (nwin, len(rows), rep, out["denisova_callrate"]))
for nm, v in out["real"].items():
    if v["n"]: print("REAL %-24s n %3d | DEN A %+.2f [%+.2f,%+.2f] out/H %.2f [%.2f,%.2f] (o%d i%d h%d) | VIN A %+.2f out/H %.2f" % (nm, v["n"], v["den"]["A"], *v["den"]["A_ci95"], v["den"]["Nout_NH"], *v["den"]["NoutNH_ci95"], v["den"]["N_out"], v["den"]["N_in"], v["den"]["N_H"], v["vin"]["A"], v["vin"]["Nout_NH"]))
for m, v in out["sims"].items():
    for c in ("shared", "private"): print("SIM %-24s %-7s n %4d | DEN A %+.2f out/H %.2f | VIN A %+.2f out/H %.2f" % (m, c, v[c]["n"], v[c]["den"]["A"], v[c]["den"]["Nout_NH"], v[c]["vin"]["A"], v[c]["vin"]["Nout_NH"]))
