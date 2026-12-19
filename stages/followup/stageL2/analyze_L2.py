# Stage L2 analysis (UNTESTED-HYPOTHESIS WORK): San+Mbuti target; archaic reference = Altai Denisovan AND Vindija (same windows); 1-Mb block jackknife; sims.
import json, glob, os, sys, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import lib_L2 as LB; P = LB.P
LD = LB.LD; SC = LB.SC; fin = lambda x: x is not None and np.isfinite(x)
W = json.load(open(LD + "results/stageL2_windows_selected.json")); sel = {(x["ch"], x["s0"]): x for x in W["selected"]}
cache = {}; rows = []; rep = 0; called = [0, 0, 0]
for (ch, s0), x in sel.items():
    f = SC + "win/%s_%d.npz" % (ch, s0)
    if not os.path.exists(f): continue
    if x["file"] not in cache: cache = {x["file"]: LB.region(SC + "reg/" + x["file"])}
    R = cache[x["file"]]; z = np.load(f); pos = R["pos"]; k = R["T"].sum(1); poly = (k > 0) & (k < R["nT"])
    out = {}
    for tag, cr, ca in (("vin", z["vr"], z["va"]), ("den", z["dr"], z["da"])):
        arch = np.full(len(pos), -1, np.int8); ii = np.searchsorted(pos, z["pos"]); der = np.where(R["fl"][ii], cr, ca); arch[ii] = np.where((cr < 0) | (ca < 0), -1, der)
        d = P.window(pos[poly], R["T"][poly], arch[poly], R["nonafr"][poly], s0, s0 + P.SUB)
        if d is None: break
        out[tag] = {y: d[y] for y in ("N_out", "N_in", "N_H", "n_called")}; out[tag + "_match"] = d["nmin"] == x["nmin"] and d["ndiag"] == x["ndiag"]
        called[0 if tag == "vin" else 1] += int((arch[poly][(pos[poly] >= s0) & (pos[poly] < s0 + P.SUB)] >= 0).sum()); called[2] += int(((pos[poly] >= s0) & (pos[poly] < s0 + P.SUB)).sum())
    if "den" not in out: continue
    rep += out["den_match"] and out["vin_match"]
    rows.append(dict(ch=ch, s0=s0, set=x["set"], cls=x["cls"], minor_nonafr=x["minor_nonafr"], yri_minor=x["yri_minor"], dxy=x["dxy"], pmin=x["pmin"], vin=out["vin"], den=out["den"]))
def stat(s, r): o = sum(x[r]["N_out"] for x in s); i = sum(x[r]["N_in"] for x in s); h = sum(x[r]["N_H"] for x in s); return np.array([(o - i) / max(o + i, 1), o / max(h, 1), o, i, h])
def summ(s, blockf=lambda x: (x["ch"], x["s0"] // 1000000)):
    if len(s) < 3: return dict(n=len(s))
    blk = {}
    for x in s: blk.setdefault(blockf(x), []).append(x)
    ks = list(blk); n = len(ks); v0 = {r: stat(s, r) for r in ("vin", "den")}; dd = v0["vin"][:2] - v0["den"][:2]
    J = np.array([np.concatenate([stat([x for k2 in ks if k2 != k_ for x in blk[k2]], r)[:2] for r in ("den", "vin")]) for k_ in ks])
    J = np.concatenate([J, J[:, 2:4] - J[:, 0:2]], 1); se = np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0)) if n >= 3 else np.full(6, np.nan)
    o = dict(n=len(s), blocks=n, pimin_over_dxy=float(np.median([x["pmin"] / x["dxy"] for x in s])))
    for j, (r, nm) in enumerate((("den", "den"), ("vin", "vin"))):
        A, R_ = v0[r][:2]; o[nm] = dict(A=float(A), A_ci95=[float(A - 1.96 * se[2 * j]), float(A + 1.96 * se[2 * j])], Nout_NH=float(R_), NoutNH_ci95=[float(R_ - 1.96 * se[2 * j + 1]), float(R_ + 1.96 * se[2 * j + 1])], N_out=int(v0[r][2]), N_in=int(v0[r][3]), N_H=int(v0[r][4]))
    o["vin_minus_den"] = dict(dA=float(dd[0]), dA_ci95=[float(dd[0] - 1.96 * se[4]), float(dd[0] + 1.96 * se[4])], dR=float(dd[1]), dR_ci95=[float(dd[1] - 1.96 * se[5]), float(dd[1] + 1.96 * se[5])])
    return o
sets = {"TRACE_shared_all6": [x for x in rows if x["set"] == "TRACE"], "scan_shared": [x for x in rows if x["set"] == "shared"], "scan_private": [x for x in rows if x["set"] == "private"]}
sets["private_present_in_YRI"] = [x for x in sets["scan_private"] if fin(x["yri_minor"]) and x["yri_minor"] >= 0.02]; sets["private_absent_in_YRI"] = [x for x in sets["scan_private"] if fin(x["yri_minor"]) and x["yri_minor"] < 0.01]
out = dict(windows_selected=len(sel), windows_used=len(rows), clade_split_reproduced_both=int(rep), call_rate_vindija=called[0] / max(called[2], 1), call_rate_denisova=called[1] / max(called[2], 1), pi_target=W["pi_target"], scan_Mb=W["scan_bp"] / 1e6,
           deep_available={s: sum(1 for x in W["all_rows"] if x["deep"] and x["set"] == s) for s in ("TRACE", "private", "shared")}, selected_n={s: sum(1 for x in W["selected"] if x["set"] == s) for s in ("TRACE", "private", "shared")},
           real={k: summ(v) for k, v in sets.items()}, sims={})
for m in ("N_base", "A1_Ragsdale2023_merger", "COUS", "G450"):
    fs = sorted(glob.glob(SC + "sim/%s_*.json" % m))
    if not fs: continue
    D = [json.load(open(f)) for f in fs]; pig = sum(d["pi_sum"] for d in D) / sum(d["bp"] for d in D)
    R = [dict(x, ch=str(k), s0=0) for k, d in enumerate(D) for x in d["rows"] if x["vin"] is not None]; thr = np.percentile([x["dxy"] / pig for x in R], 50); R = [x for x in R if x["dxy"] / pig >= thr]
    bf = lambda x: (x["ch"], 0)
    sh = [x for x in R if x["minor_nonafr"] >= 0.02]; pr = [x for x in R if x["minor_nonafr"] < 0.01]
    out["sims"][m] = dict(chunks=len(D), shared=summ(sh, bf), private=summ(pr, bf), private_present_in_YRI=summ([x for x in pr if fin(x["yri_minor"]) and x["yri_minor"] >= 0.02], bf), private_absent_in_YRI=summ([x for x in pr if fin(x["yri_minor"]) and x["yri_minor"] < 0.01], bf))
json.dump(out, open(LD + "results/stageL2_san_mbuti_denisova.json", "w"), indent=1)
print({k: v for k, v in out.items() if k not in ("real", "sims")})
for k, v in out["real"].items():
    if v["n"] >= 3: print("REAL %-24s n %3d blk %3d | DEN A %+.2f [%+.2f,%+.2f] R %.2f [%.2f,%.2f] | VIN A %+.2f [%+.2f,%+.2f] R %.2f | V-D dA %+.2f [%+.2f,%+.2f]" % (k, v["n"], v["blocks"], v["den"]["A"], *v["den"]["A_ci95"], v["den"]["Nout_NH"], *v["den"]["NoutNH_ci95"], v["vin"]["A"], *v["vin"]["A_ci95"], v["vin"]["Nout_NH"], v["vin_minus_den"]["dA"], *v["vin_minus_den"]["dA_ci95"]))
for m, d in out["sims"].items():
    for c in ("shared", "private"):
        v = d[c]; print("SIM %-24s %-8s n %4d | DEN A %+.2f R %.2f | VIN A %+.2f R %.2f | V-D dA %+.2f" % (m, c, v["n"], v["den"]["A"], v["den"]["Nout_NH"], v["vin"]["A"], v["vin"]["Nout_NH"], v["vin_minus_den"]["dA"]))
