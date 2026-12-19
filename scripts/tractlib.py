"""GD-78: shared tract-length code, copied from catalog/traits_and_two_waves/partB_two_waves.py (primary per-SNP method).
UNTESTED HYPOTHESIS WORK."""
import numpy as np, pyBigWig
CAT = "/workspace/ghost-dna/catalog/"; GEN = 29.0
bw = pyBigWig.open(CAT + "followup5/maps/decode2019_recombAvg_hg38.bw")
_p = {}
def cm_decode(ch, s, e):
    return float(np.nansum(bw.values("chr" + ch, int(s), int(e), numpy=True))) / 1e6
def cm_pyrho(ch, s, e):
    if ch not in _p:
        arr = []
        for l in open(CAT + "followup5/maps/hg38/YRI/YRI_recombination_map_hg38_chr_%s.bed" % ch):
            if l.startswith("#"): continue
            t = l.split(); arr.append((int(t[1]), int(t[2]), float(t[3])))
        _p[ch] = np.array(arr)
    a = _p[ch]; m = (a[:, 1] > s) & (a[:, 0] < e)
    ov = np.minimum(a[m, 1], e) - np.maximum(a[m, 0], s)
    return float((a[m, 2] * ov).sum()) * 100.0
def clusters(ps, gap=5000):
    out = []; cur = []
    for i, p in enumerate(ps):
        if cur and p - ps[cur[-1]] > gap: out.append(cur); cur = []
        cur.append(i)
    if cur: out.append(cur)
    return out
CODE = {"A": 65, "C": 67, "G": 71, "T": 84}
def tract(pos, ref, alt, Hall, blk_full, ord_full, b, e, flank=150000):
    """pos/ref/alt: window sites; Hall: sites x haplotypes (0/1 alt dosage); blk_full/ord_full: masks over haplotypes.
    Identical logic to partB_two_waves.py primary method."""
    B = b - flank; E = e + flank; L = E - B + 1
    ref = np.array([CODE.get(str(x), 0) for x in ref]); alt = np.array([CODE.get(str(x), 0) for x in alt])
    AL = np.where(Hall == 1, alt[:, None], ref[:, None]).astype(np.int16)
    idx = pos - B; inr = (idx >= 0) & (idx < L)
    def cons(mask):
        s = np.zeros(L, np.int16); fr = (AL[:, mask] == alt[:, None]).mean(1)
        ii = idx[inr]; s[ii] = np.where(fr[inr] >= 0.5, alt[inr], ref[inr]); return s
    deep = cons(blk_full); ordc = cons(ord_full)
    mk = []
    for k, p in enumerate(pos):
        j = p - B
        if j < 0 or j >= L or not (B <= p <= E): continue
        if not (deep[j] > 0 and ordc[j] > 0 and deep[j] != ordc[j]): continue
        mk.append(k)
    mkpos = pos[mk]
    cl = clusters(list(mkpos), 5000)
    core_cl = [cc for cc in cl if any(b <= mkpos[i] <= e for i in cc)]
    if not core_cl: return None
    main = max(core_cl, key=len)
    fi, li = mk[main[0]], mk[main[-1]]
    first, last = int(pos[fi]), int(pos[li])
    allpos = pos[(pos >= B) & (pos <= E)]
    left_next = int(allpos[allpos < first].max()) if (allpos < first).any() else first
    right_next = int(allpos[allpos > last].min()) if (allpos > last).any() else last
    cens_L = first - B < 5000; cens_R = E - last < 5000
    mid_s = (left_next + first) // 2; mid_e = (last + right_next) // 2
    rec = dict(n_deep_haps=int(blk_full.sum()), n_ordinary_haps=int(ord_full.sum()), n_markers_total=len(mk), n_markers_in_tract=len(main),
               tract_start_hg38=first, tract_end_hg38=last, length_bp=last - first + 1, length_kb=round((last - first + 1) / 1000, 3),
               midpoint_length_kb=round((mid_e - mid_s + 1) / 1000, 3),
               left_censored_at_window_edge=bool(cens_L), right_censored_at_window_edge=bool(cens_R))
    return rec, (mid_s, mid_e)
def add_maps(rec, ch, first, last, mid):
    for lab, (s, ee) in (("", (first, last)), ("midpoint_", mid)):
        bp = ee - s + 1
        cd = cm_decode(ch, s, ee + 1); cp = cm_pyrho(ch, s, ee + 1)
        rec[lab + "decode2019_cM"] = round(cd, 5); rec[lab + "pyrhoYRI_cM"] = round(cp, 5)
        rec[lab + "decode_mean_cM_per_Mb"] = round(cd / bp * 1e6, 4); rec[lab + "pyrho_mean_cM_per_Mb"] = round(cp / bp * 1e6, 4)
        for m_, cm in (("decode", cd), ("pyrho", cp)):
            t = 100.0 / cm if cm > 0 else None
            rec[lab + "length_age_years_" + m_] = round(t * GEN) if t else None
    return rec
