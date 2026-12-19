"""True ghost-derived tract measurement from recorded migrations (AFR -> GHOST pulse at 250 ka).
UNTESTED HYPOTHESIS WORK."""
import numpy as np
AFR_POP, GHOST_POP = 0, 6

def ghost_intervals_by_hap(ts, NA):
    mt = ts.tables.migrations
    sel = (mt.source == AFR_POP) & (mt.dest == GHOST_POP)
    ml = mt.left[sel]; mr = mt.right[sel]; mn = mt.node[sel]
    H = [[] for _ in range(NA)]
    if len(mn) == 0: return H
    order = np.argsort(ml); ml, mr, mn = ml[order], mr[order], mn[order]
    for tree in ts.trees():
        l, r = tree.interval
        i0 = np.searchsorted(ml, r, side="left")
        if i0 == 0: continue
        idx = np.nonzero(mr[:i0] > l)[0]
        if len(idx) == 0: continue
        for nd in mn[idx]:
            for s in tree.samples(int(nd)):
                if s < NA: H[s].append((l, r))
    return H

def merge(iv, gap=0.0):
    iv = sorted(iv); out = []
    for a, b in iv:
        if out and a - out[-1][1] <= gap + 1e-6: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out

def true_tracts_for_window(H, carriers, s, e, gap):
    """For each carrier haplotype, the merged ghost tract overlapping [s,e). Returns list of lengths bp and coverage."""
    lens = []; covs = []
    for h in carriers:
        mm = merge(H[h], gap)
        ov = [(a, b) for a, b in mm if b > s and a < e]
        if not ov: continue
        a, b = max(ov, key=lambda t: min(t[1], e) - max(t[0], s))
        lens.append(b - a)
        raw = merge([x for x in H[h] if x[1] > a and x[0] < b], 0.0)
        covs.append(sum(min(y, b) - max(x, a) for x, y in raw) / (b - a))
    return lens, covs
