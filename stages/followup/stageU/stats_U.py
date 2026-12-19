# Stage U: per-tract divergence statistics shared by real data and simulations. UNTESTED-HYPOTHESIS WORK.
# A TRACE hap1/hap2 label does not always match 1000G VCF phase (stage T), so the statistic is INDIVIDUAL-level: for a call on
# haplotype a, both haplotypes of that individual are scored and the one with the larger mean divergence to all other YRI
# haplotypes is used ("deeper of the two"); controls use the same rule, so the comparison is symmetric.
import numpy as np
FL = 100000; NIN = 8; NFL = 10
def tract_stats(pos, G, a, x, y, nsub=None, rng=None, FL=FL, cov=None):
    """pos: sorted site positions (bp); G: sites x haps (0/1); a: called haplotype index (partner = a^1); tract [x, y) bp.
    Returns None if the window [x-FL, y+FL) is not covered. Output vector: L, d_in, d_left, d_right, dmin_in, n_in, profile(28) [per kb]."""
    c0, c1 = (pos[0], pos[-1]) if cov is None else cov
    if c0 > x - FL or c1 < y + FL: return None
    i0 = np.searchsorted(pos, x - FL); i1 = np.searchsorted(pos, y + FL)
    sub = G[i0:i1]; p = pos[i0:i1]; nh = G.shape[1]
    oth = np.array([h for h in range(nh) if h != a and h != (a ^ 1)])
    if nsub is not None and len(oth) > nsub: oth = np.sort(rng.choice(oth, nsub, replace=False))
    O = sub[:, oth].astype(np.int8); L = float(y - x); best = None
    for h in (a, a ^ 1):
        xa = sub[:, h].astype(np.int8)[:, None]; D = np.where(xa == 1, 1 - O, O)
        v = D.mean(1); ins = (p >= x) & (p < y); m = v[ins].sum() / L
        if best is None or m > best[0]: best = (m, v, D)
    m, v, D = best; ins = (p >= x) & (p < y); left = (p >= x - FL) & (p < x); right = (p >= y) & (p < y + FL)
    dmin = D[ins].sum(0).min() / L if ins.any() else np.nan
    prof = []
    eL = np.linspace(x - FL, x, NFL + 1); eI = np.linspace(x, y, NIN + 1); eR = np.linspace(y, y + FL, NFL + 1)
    for e in (eL, eI, eR):
        for j in range(len(e) - 1):
            mk = (p >= e[j]) & (p < e[j + 1]); prof.append(v[mk].sum() / (e[j + 1] - e[j]))
    return np.array([L, m, v[left].sum() / FL, v[right].sum() / FL, dmin, ins.sum()] + prof, np.float64)
HEAD = ["L", "d_in", "d_left", "d_right", "dmin_in", "n_in"] + ["pL%d" % i for i in range(NFL)] + ["pI%d" % i for i in range(NIN)] + ["pR%d" % i for i in range(NFL)]
