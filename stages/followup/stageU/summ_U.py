# Stage U summaries: real vs simulated tract-shape statistics. UNTESTED-HYPOTHESIS WORK.
import sys, os, glob, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); import stats_U as ST
U = "/workspace/ghost-dna/followup/stageU/"; SC = U + "scratch/"
CLS = {0: "S", 1: "P", 2: "O", 3: "N"}
PL = slice(7, 17); PI = slice(17, 25); PR = slice(25, 35)
def summ(R):
    """R rows: cls, L, d_in, d_left, d_right, dmin_in, n_in, prof(28), truefrac, post/span, t2"""
    if len(R) == 0: return None
    L = R[:, 1]; din = R[:, 2]; fl = (R[:, 3] + R[:, 4]) / 2; prof = R[:, 7:35]; far = np.c_[prof[:, 0:5], prof[:, 23:28]].mean(1)
    ok = far > 0; pn = prof[ok] / far[ok, None]
    edge_in = (pn[:, 10] + pn[:, 17]).mean() / 2; edge_out = (pn[:, 9] + pn[:, 18]).mean() / 2; plateau = pn[:, 13:15].mean()
    Ri = din / np.maximum(fl, 1e-9)
    return dict(n=int(len(R)), L_mean_kb=float(L.mean() / 1e3), L_median_kb=float(np.median(L) / 1e3), L_excess50_kb=float((L.mean() - 5e4) / 1e3), P_gt100kb=float((L > 1e5).mean()), P_gt150kb=float((L > 1.5e5).mean()),
                d_in_per_kb=float(din.mean() * 1e3), d_flank_per_kb=float(fl.mean() * 1e3), R_means=float(din.mean() / fl.mean()), R_median=float(np.median(Ri)), frac_R_ge_1p5=float((Ri >= 1.5).mean()), frac_R_ge_2=float((Ri >= 2).mean()),
                dmin_rel=float(np.nanmean(R[:, 5]) / fl.mean()), edge_in=float(edge_in), edge_out=float(edge_out), plateau=float(plateau), sharp_J=float((edge_in - edge_out) / max(plateau - 1.0, 1e-6)), profile=[float(v) for v in pn.mean(0)])
def boot(R, groups, f, B=400, seed=1):
    rng = np.random.default_rng(seed); ug = np.unique(groups); out = []
    idx = {g: np.where(groups == g)[0] for g in ug}
    for _ in range(B):
        pick = rng.choice(ug, len(ug)); ii = np.concatenate([idx[g] for g in pick]); s = summ(R[ii]); out.append(f(s))
    return np.percentile(out, [2.5, 97.5]).tolist()
