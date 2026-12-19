# Stage I2a: delete-one-1Mb-block jackknife of A and N_out/N_H (UNTESTED-HYPOTHESIS WORK)
import json, numpy as np
I = "/workspace/ghost-dna/followup/stageI/"; R = json.load(open(I + "results/stageI_real_windows.json")); pig = R["pi_genome"]; rows = R["windows"]
thr = {q: np.percentile([r["dxy"] / pig for r in rows if r["cls"] == "X"], q) for q in (50, 90)}
sets = {"TRACE_shared_all6": lambda r: r["cls"] == "S", "scan_shared": lambda r: r["cls"] == "X" and r["minor_nonafr"] >= 0.02, "scan_private": lambda r: r["cls"] == "X" and r["minor_nonafr"] < 0.01}
def stat(s):
    o = sum(r["N_out"] for r in s); i = sum(r["N_in"] for r in s); h = sum(r["N_H"] for r in s); return (o - i) / max(o + i, 1), o / max(h, 1)
out = {}
for q in (50, 90):
    for nm, c in sets.items():
        s = [r for r in rows if c(r) and r["dxy"] / pig >= thr[q]]; blk = {}
        for r in s: blk.setdefault((r["ch"], r["s0"] // 1000000), []).append(r)
        keys = list(blk); A0, R0 = stat(s); n = len(keys)
        jk = np.array([stat([r for k2 in keys if k2 != k for r in blk[k2]]) for k in keys])
        ps = n * np.array([A0, R0]) - (n - 1) * jk; se = np.sqrt((n - 1) / n * ((jk - jk.mean(0)) ** 2).sum(0))
        big = max(len(v) for v in blk.values())
        out["%s_q%d" % (nm, q)] = dict(windows=len(s), blocks=n, max_windows_per_block=big, A=A0, A_jk_se=float(se[0]), A_ci95=[float(A0 - 1.96 * se[0]), float(A0 + 1.96 * se[0])],
                                       Nout_NH=R0, NoutNH_jk_se=float(se[1]), NoutNH_ci95=[float(R0 - 1.96 * se[1]), float(R0 + 1.96 * se[1])],
                                       A_min_leave1=float(jk[:, 0].min()), NoutNH_min_leave1=float(jk[:, 1].min()))
json.dump(out, open(I + "results/stageI2_jackknife.json", "w"), indent=1)
for k, v in out.items(): print("%-24s win %3d blocks %3d maxblk %2d A %+.2f [%+.2f,%+.2f] minL1 %+.2f | out/H %.2f [%.2f,%.2f] minL1 %.2f" % (k, v["windows"], v["blocks"], v["max_windows_per_block"], v["A"], *v["A_ci95"], v["A_min_leave1"], v["Nout_NH"], *v["NoutNH_ci95"], v["NoutNH_min_leave1"]))
