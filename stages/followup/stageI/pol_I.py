# Stage I polarity core (UNTESTED-HYPOTHESIS WORK). Identical code is applied to real data and to msprime simulations.
# Per 10-kb sub-window: split the African (YRI) haplotypes into 2 clades (average-linkage on Hamming distance, scipy), keep clear bimodal splits,
# then count clade-level sites relative to the Neanderthal (Vindija) genotype:
#   N_out: major clade derived (>=90%), minor ancestral (<=10%), Vindija carries derived   -> topology ((H_maj, Nea), H_min)
#   N_in : minor derived, major ancestral, Vindija derived                                  -> ((H_min, Nea), H_maj)
#   N_H  : major derived, minor ancestral, Vindija ancestral;  N_Hmin: minor derived, major ancestral, Vindija ancestral
import numpy as np, os
VMIN = int(os.environ.get('VMIN', 1))
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist, squareform
SUB = 10000; MIN_MINOR = 3; MIN_DIAG = 5; BIMOD = 2.0; HI, LO = 0.9, 0.1
def hwe_het_excess(h):   # h: sites x haps (diploid pairs 2i,2i+1); returns -log10 p (one-sided het excess, chi-square approx)
    from scipy.stats import chi2
    a = h[:, 0::2]; b = h[:, 1::2]; n = a.shape[1]; het = (a != b).sum(1); p = (a.sum(1) + b.sum(1)) / (2 * n); e = 2 * p * (1 - p) * n
    with np.errstate(invalid="ignore", divide="ignore"):
        F = 1 - het / e; x2 = n * F ** 2
    pv = chi2.sf(x2, 1) / 2; pv[~(het > e)] = 1.0; return pv
def window(pos, H, arch, nonafr, s0, s1):
    """pos: site positions; H: sites x haps (derived=1); arch: Vindija derived count (-1 = not called); nonafr: derived freq outside Africa.
    Returns dict or None if no clear 2-clade split."""
    m = (pos >= s0) & (pos < s1)
    if m.sum() < 10: return None
    X = H[m].T.astype(np.float32)               # haps x sites
    D = squareform(pdist(X, "cityblock"))
    lab = fcluster(linkage(pdist(X, "cityblock"), "average"), 2, "maxclust")
    c1 = lab == 1; c2 = ~c1
    if c1.sum() == 0 or c2.sum() == 0: return None
    mn, mj = (c1, c2) if c1.sum() <= c2.sum() else (c2, c1)
    nmin = int(mn.sum()); nh = len(lab)
    if nmin < MIN_MINOR: return None
    L = float(s1 - s0)
    dxy = D[np.ix_(mn, mj)].mean() / L
    pmin = D[np.ix_(mn, mn)][np.triu_indices(nmin, 1)].mean() / L if nmin > 1 else 0.0
    pmaj = D[np.ix_(mj, mj)][np.triu_indices(int(mj.sum()), 1)].mean() / L
    Hm = H[m]; fmin = Hm[:, mn].mean(1); fmaj = Hm[:, mj].mean(1)
    diag = ((fmin >= HI) & (fmaj <= LO)) | ((fmaj >= HI) & (fmin <= LO))
    if diag.sum() < MIN_DIAG or dxy < BIMOD * max(pmin, pmaj): return None
    a = arch[m]; called = a >= 0; V = a >= VMIN; VA = a == 0
    o = dict(s0=int(s0), nmin=nmin, fmin=nmin / nh, dxy=dxy, pmin=pmin, pmaj=pmaj, ndiag=int(diag.sum()),
             N_out=int((called & V & (fmaj >= HI) & (fmin <= LO)).sum()), N_in=int((called & V & (fmin >= HI) & (fmaj <= LO)).sum()),
             N_H=int((VA & (fmaj >= HI) & (fmin <= LO)).sum()), N_Hmin=int((VA & (fmin >= HI) & (fmaj <= LO)).sum()),
             n_called=int(called.sum()))
    # frequency of the minor-clade haplotype outside Africa, from the clade-diagnostic sites
    na = nonafr[m][diag]; minor_der = (fmin >= HI)[diag]; fz = np.where(minor_der, na, 1 - na); o["minor_nonafr"] = float(np.nanmean(fz)) if np.isfinite(fz).any() else np.nan
    return o
def best_window(pos, H, arch, nonafr, b0, b1):
    """Best (deepest d_XY) clear-bimodal 10-kb sub-window in [b0, b1) (5-kb steps)."""
    best = None
    for s in range(int(b0), int(max(b0 + 1, b1 - SUB + 1)), SUB // 2):
        w = window(pos, H, arch, nonafr, s, s + SUB)
        if w is not None and (best is None or w["dxy"] > best["dxy"]): best = w
    return best
