# Stage I2b summary: A and N_out/N_H for pan-African vs West-Africa-only Africa-private windows, with 1-Mb block jackknife (UNTESTED-HYPOTHESIS WORK)
import json, numpy as np
I = "/workspace/ghost-dna/followup/stageI/"; D = json.load(open(I + "results/stageI2_private_split_windows.json")); W = [w for w in D["windows"] if w.get("i2") == "ok"]
def stat(s):
    o = sum(r["N_out"] for r in s); i = sum(r["N_in"] for r in s); h = sum(r["N_H"] for r in s); return (o - i) / max(o + i, 1), o / max(h, 1), o, i, h
def jk(s):
    blk = {}
    for r in s: blk.setdefault((r["ch"], r["s0"] // 1000000), []).append(r)
    ks = list(blk); n = len(ks)
    if n < 3: return [np.nan, np.nan], n
    J = np.array([stat([r for k2 in ks if k2 != k for r in blk[k2]])[:2] for k in ks]); se = np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0)); return se.tolist(), n
nan = lambda x: x is None or not np.isfinite(x)
cls = {"panAfrican": [w for w in W if w["lwk_minor"] >= 0.01 or (not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] >= 0.02)],
       "WestAfricaOnly": [w for w in W if w["lwk_minor"] < 0.01 and not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] < 0.01],
       "LWK_present": [w for w in W if w["lwk_minor"] >= 0.01], "LWK_absent": [w for w in W if w["lwk_minor"] < 0.01],
       "SanMbuti_present": [w for w in W if not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] >= 0.02], "SanMbuti_absent": [w for w in W if not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] < 0.01]}
out = {"n_ok": len(W), "n_total": len(D["windows"]), "clade_split_reproduced": int(sum(w["i2_match"] for w in W)), "kg_bytes": D["kg_bytes"], "htslib_rchar": D["htslib_rchar"],
       "lwk_minor_median": float(np.median([w["lwk_minor"] for w in W])), "sanmbuti_sites_median": float(np.median([w["sanmbuti_sites"] for w in W]))}
for k, s in cls.items():
    if not s: out[k] = dict(n=0); continue
    A, Rr, o, i, h = stat(s); se, nb = jk(s)
    out[k] = dict(n=len(s), blocks=nb, A=A, A_ci95=[A - 1.96 * se[0], A + 1.96 * se[0]], Nout_NH=Rr, NoutNH_ci95=[Rr - 1.96 * se[1], Rr + 1.96 * se[1]], N_out=o, N_in=i, N_H=h,
                  pimin_over_dxy_median=float(np.median([r["pmin"] / r["dxy"] for r in s])), minor_freq_median=float(np.median([r["fmin"] for r in s])))
out["windows_panAfrican"] = [[w["ch"], w["s0"], w["s0"] + 10000] for w in cls["panAfrican"]]; out["windows_WestAfricaOnly"] = [[w["ch"], w["s0"], w["s0"] + 10000] for w in cls["WestAfricaOnly"]]
json.dump(out, open(I + "results/stageI2_private_split.json", "w"), indent=1)
print({k: out[k] for k in ("n_ok", "n_total", "clade_split_reproduced", "kg_bytes", "htslib_rchar", "lwk_minor_median", "sanmbuti_sites_median")})
for k in cls:
    v = out[k]
    if v.get("n"): print("%-18s n %3d blk %3d A %+.2f [%+.2f,%+.2f] out/H %.2f [%.2f,%.2f] pimin/dxy %.2f minfreq %.3f" % (k, v["n"], v["blocks"], v["A"], *v["A_ci95"], v["Nout_NH"], *v["NoutNH_ci95"], v["pimin_over_dxy_median"], v["minor_freq_median"]))
