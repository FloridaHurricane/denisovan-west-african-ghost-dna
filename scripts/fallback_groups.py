"""Fallback deep/ordinary grouping for loci where ape_check/groups.define_groups finds no candidate
(its 'ordinary' set, score <= 0.30, must hold >= 30% of African copies). Same PCA score; choose flip and threshold so the
deep-copy fraction is closest to the catalog frequency; ordinary = the lower half of scores, excluding the deep copies."""
import numpy as np
def define_groups_fallback(H, f_expect):
    af = H.mean(1); priv = (af >= 0.025) & (af <= 0.975)
    P = H[priv].astype(np.float32); Pc = P - P.mean(1, keepdims=True)
    u = np.ones(Pc.shape[0], np.float32)
    for _ in range(30):
        v = Pc.T @ u; v /= max(np.linalg.norm(v), 1e-9)
        u = Pc @ v; u /= max(np.linalg.norm(u), 1e-9)
    if u.sum() < 0: u = -u
    core = u > 0.25 * u.max()
    if core.sum() < 10: core = np.ones(len(u), bool)
    best = None
    for flip in (0, 1):
        Q = 1 - P if flip else P
        sc = Q[core].mean(0); p99 = np.percentile(sc, 99)
        for thr in np.round(np.arange(0.30, 0.96, 0.025), 3):
            t = max(thr, 0.5 * p99) if thr == 0.30 else thr
            blk = sc >= t; f = blk.mean()
            if f < 0.02 or f > 0.5: continue
            err = abs(f - f_expect)
            if best is None or err < best[0] - 1e-9: best = (err, flip, float(t), blk, sc)
    err, flip, t, blk, sc = best
    ordi = (sc <= np.quantile(sc, 0.5)) & ~blk
    return dict(blk=blk, ord=ordi, f_blk=float(blk.mean()), flip=flip, thr=t, freq_err=float(err))
