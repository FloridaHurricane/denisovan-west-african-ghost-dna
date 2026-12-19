# Stage I summary (UNTESTED-HYPOTHESIS WORK): polarity statistics per tract class, real vs calibration simulations.
import json, glob, os, sys, numpy as np
I = "/workspace/ghost-dna/followup/stageI/"
R = json.load(open(I + "results/stageI_real_windows.json")); PIG = R["pi_genome"]
def summ(rows, pig, deep, seed=1):
    rows = [r for r in rows if r["dxy"] / pig >= deep]
    if not rows: return dict(n=0)
    a = {k: np.array([r[k] for r in rows], float) for k in ("N_out", "N_in", "N_H", "N_Hmin", "pmin", "dxy", "fmin")}
    o, i, h = a["N_out"].sum(), a["N_in"].sum(), a["N_H"].sum()
    rng = np.random.default_rng(seed); B = rng.integers(0, len(rows), (2000, len(rows)))
    Ab = [(a["N_out"][b].sum() - a["N_in"][b].sum()) / max(a["N_out"][b].sum() + a["N_in"][b].sum(), 1) for b in B]
    Rb = [a["N_out"][b].sum() / max(a["N_H"][b].sum(), 1) for b in B]
    ratio = a["pmin"] / a["dxy"]
    return dict(n=len(rows), N_out=int(o), N_in=int(i), N_H=int(h), N_Hmin=int(a["N_Hmin"].sum()),
                A=float((o - i) / max(o + i, 1)), A_ci=[float(np.percentile(Ab, 2.5)), float(np.percentile(Ab, 97.5))],
                Nout_over_NH=float(o / max(h, 1)), Nout_over_NH_ci=[float(np.percentile(Rb, 2.5)), float(np.percentile(Rb, 97.5))],
                pimin_over_dxy_median=float(np.median(ratio)), pimin_over_dxy_iqr=[float(np.percentile(ratio, 25)), float(np.percentile(ratio, 75))],
                depth_median=float(np.median(a["dxy"] / pig)), minor_freq_median=float(np.median(a["fmin"])), frac_out_gt_in=float(np.mean(a["N_out"] > a["N_in"])))
def classes(rows):
    return {"private": [r for r in rows if r["cls"] == "X" and np.isfinite(r["minor_nonafr"]) and r["minor_nonafr"] < 0.01],
            "shared": [r for r in rows if r["cls"] == "X" and np.isfinite(r["minor_nonafr"]) and r["minor_nonafr"] >= 0.02]}
out = {"real": {}, "sims": {}, "pi_genome_real": PIG, "vindija_callrate_real": R["vindija_callrate"]}
rows = R["windows"]; clean = [r for r in rows if not r["segdup"] and r["hwe_n"] < 2]
QS = (50, 90, 98)
def thr(rows, pig, q): return float(np.percentile([r["dxy"] / pig for r in rows if r["cls"] == "X"], q))
for q in QS:
    deep = thr(rows, PIG, q); d = {"depth_threshold": deep}
    d["TRACE_shared_all6"] = summ([r for r in rows if r["cls"] == "S"], PIG, deep)
    d["TRACE_shared_all6_clean"] = summ([r for r in clean if r["cls"] == "S"], PIG, deep)
    for k, v in classes(rows).items(): d["scan_" + k] = summ(v, PIG, deep)
    for k, v in classes(clean).items(): d["scan_" + k + "_clean"] = summ(v, PIG, deep)
    out["real"]["q%d" % q] = d
out["real"]["flags"] = dict(S_bimodal=sum(r["cls"] == "S" for r in rows), S_segdup=sum(r["cls"] == "S" and r["segdup"] for r in rows), S_hwe2=sum(r["cls"] == "S" and r["hwe_n"] >= 2 for r in rows),
                            X_bimodal=sum(r["cls"] == "X" for r in rows), X_segdup=sum(r["cls"] == "X" and r["segdup"] for r in rows), X_hwe2=sum(r["cls"] == "X" and r["hwe_n"] >= 2 for r in rows))
for m in ("N_base", "A1_Ragsdale2023_merger", "COUS", "G450"):
    fs = sorted(glob.glob(I + "scratch/sim/%s_*.json" % m))
    if not fs: continue
    J = [json.load(open(f)) for f in fs]; pig = sum(j["pi_sum"] for j in J) / sum(j["bp"] for j in J); rr = [r for j in J for r in j["rows"]]
    out["sims"][m] = {"chunks": len(J), "Mb": len(J) * 5, "pi_genome": pig}
    for q in QS:
        deep = thr(rr, pig, q); out["sims"][m]["q%d" % q] = dict({"scan_" + k: summ(v, pig, deep) for k, v in classes(rr).items()}, depth_threshold=deep)
json.dump(out, open(I + "results/stageI_polarity.json", "w"), indent=1)
f = lambda s: "n=%d out=%d in=%d H=%d A=%+.2f[%+.2f,%+.2f] out/H=%.2f pimin/dxy=%.2f depth=%.1f" % (s["n"], s["N_out"], s["N_in"], s["N_H"], s["A"], *s["A_ci"], s["Nout_over_NH"], s["pimin_over_dxy_median"], s["depth_median"]) if s.get("n") else "n=0"
print("real pi_genome %.2e callrate %.2f flags %s" % (PIG, R["vindija_callrate"], out["real"]["flags"]))
for deep in ("q50", "q90", "q98"):
    print(deep)
    for k, s in out["real"][deep].items():
        if k != "depth_threshold": print("  REAL %-28s %s" % (k, f(s)))
    for m, v in out["sims"].items():
        for k, s in v[deep].items():
            if k != "depth_threshold": print("  SIM %-8s %-12s %s" % (m[:8], k, f(s)))
