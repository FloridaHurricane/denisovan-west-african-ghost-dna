#!/usr/bin/env python3
"""GD-76 Part B: unbroken length of the deep-African haplotype stretch at all 34 Denisovan-looking stretches, and a
"two waves" test against the Africa-Denisovan split age. UNTESTED HYPOTHESIS WORK.

Primary (per-SNP, same definition as task2_tract_lengths.py): marker = majority allele of the deep African group differs from
majority allele of the ordinary African group, at a modern SNP where the Denisovan reference base is called. Tract = longest
run of markers (gaps <= 5 kb) overlapping the catalog core. Length = first to last marker. Midpoint estimate extends each end
to halfway toward the next SNP.
Secondary (sliding window): 5 kb bins of deep-vs-ordinary consensus differences per Denisovan-called kb, smoothed over 3 bins;
walk outward from the core until 2 consecutive bins fall below background + 0.5*(core - background) (as step2 in
denisovan_origin). Reported as sensitivity only.
Maps: deCODE 2019 sex-averaged (cM/Mb bigwig) and pyrho YRI (per-base per-generation rate; x100 = cM). E[L] age = 1/(r t),
29 yr/generation."""
import sys, csv, json, os, numpy as np, pyBigWig
from scipy import stats
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
import build_seqs as BS
AD = BS.AD
G = "/workspace/ghost-dna/"; CAT = G + "catalog/"; O = CAT + "traits_and_two_waves/"; GEN = 29.0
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

ref34 = {r["id"]: r for r in csv.DictReader(open(CAT + "superarchaic_overlap/superarchaic_inversions_genes_34.tsv"), delimiter="\t")}
ape = {r["id"]: r for r in csv.DictReader(open(CAT + "ape_check/ape_check_34.tsv"), delimiter="\t")}
den = {r["id"]: r for r in csv.DictReader(open(CAT + "denisovan_origin/denisovan_origin_34.tsv"), delimiter="\t")}
# table order used in the chat list (sorted by chromosome then position, hg19)
order = sorted(ref34, key=lambda k: (int(ref34[k]["chrom"][3:]), int(ref34[k]["hg19_start"])))
num = {k: i + 1 for i, k in enumerate(order)}

def clusters(ps, gap=5000):
    out = []; cur = []
    for i, p in enumerate(ps):
        if cur and p - ps[cur[-1]] > gap: out.append(cur); cur = []
        cur.append(i)
    if cur: out.append(cur)
    return out

rows = []; profiles = {}
for nm in order:
    w = dict(np.load(CAT + "denisovan_origin/windows/%s.npz" % nm)); c = dict(np.load(CAT + "denisovan_origin/scratch/step34/core_%s.npz" % nm))
    ch = str(w["ch"]); b = int(w["b38"]); e = int(w["e38"]); b0 = int(w["b0"]); e0 = int(w["e0"])
    B = b - 150000; E = e + 150000; L = E - B + 1
    p38 = AD.map19to38(w["den_pos19"], w["blocks19"])
    refseq = np.zeros(L, np.int16); ok = (p38 >= B) & (p38 <= E); refseq[p38[ok] - B] = w["den_ref"][ok]
    H = np.unpackbits(w["H"], axis=1)[:, :8182]
    ref = np.array([AD.CODE.get(str(x), 0) for x in w["ref"]]); alt = np.array([AD.CODE.get(str(x), 0) for x in w["alt"]])
    AL = np.where(H == 1, alt[:, None], ref[:, None]).astype(np.int16)
    pos = w["pos"]; pos19 = w["pos19"]; idx = pos - B; inr = (idx >= 0) & (idx < L)
    blk = c["blk_full"]; ordf = c["ord_full"]
    def cons(mask):
        s = refseq.copy(); fr = (AL[:, mask] == alt[:, None]).mean(1)
        ii = idx[inr]; s[ii] = np.where(fr[inr] >= 0.5, alt[inr], ref[inr]); return s
    deep = cons(blk); ordc = cons(ordf)
    mk = []; mk_strong = []
    fb_all = (AL == alt[:, None])
    for k, p in enumerate(pos):
        j = p - B
        if j < 0 or j >= L or not (B <= p <= E): continue
        if not (deep[j] > 0 and ordc[j] > 0 and deep[j] != ordc[j]): continue
        mk.append(k)
    mkpos = pos[mk]
    cl = clusters(list(mkpos), 5000)
    core_cl = [cc for cc in cl if any(b <= mkpos[i] <= e for i in cc)]
    main = max(core_cl, key=len)
    fi, li = mk[main[0]], mk[main[-1]]
    first, last = int(pos[fi]), int(pos[li])
    # outer SNPs
    allpos = pos[(pos >= B) & (pos <= E)]
    left_next = int(allpos[allpos < first].max()) if (allpos < first).any() else first
    right_next = int(allpos[allpos > last].min()) if (allpos > last).any() else last
    cens_L = first - B < 5000; cens_R = E - last < 5000
    mid_s = (left_next + first) // 2; mid_e = (last + right_next) // 2
    def h19(p):
        k = int(np.argmin(np.abs(pos - p))); return int(pos19[k] + (p - pos[k]))
    rec = dict(n=num[nm], id=nm, chrom="chr" + ch, hg19_core_start=int(ref34[nm]["hg19_start"]), hg38_core_start=b, hg38_core_end=e,
               papuan_shared=ref34[nm]["papuan_shared"], genes=ref34[nm]["genes_overlapping"] or "intergenic",
               n_deep_haps=int(blk.sum()), n_ordinary_haps=int(ordf.sum()), n_markers_total=len(mk), n_markers_in_tract=len(main),
               tract_start_hg38=first, tract_end_hg38=last, tract_start_hg19=h19(first), tract_end_hg19=h19(last),
               length_bp=last - first + 1, length_kb=round((last - first + 1) / 1000, 3),
               midpoint_length_kb=round((mid_e - mid_s + 1) / 1000, 3),
               left_censored_at_window_edge=bool(cens_L), right_censored_at_window_edge=bool(cens_R))
    for lab, (s, ee) in (("", (first, last)), ("midpoint_", (mid_s, mid_e))):
        bp = ee - s + 1
        cd = cm_decode(ch, s, ee + 1); cp = cm_pyrho(ch, s, ee + 1)
        rec[lab + "decode2019_cM"] = round(cd, 5); rec[lab + "pyrhoYRI_cM"] = round(cp, 5)
        rec[lab + "decode_mean_cM_per_Mb"] = round(cd / bp * 1e6, 4); rec[lab + "pyrho_mean_cM_per_Mb"] = round(cp / bp * 1e6, 4)
        for m_, cm in (("decode", cd), ("pyrho", cp)):
            t = 100.0 / cm if cm > 0 else None
            rec[lab + "length_age_years_" + m_] = round(t * GEN) if t else None
    # divergence inside tract vs flanks (deep vs ordinary consensus differences per kb)
    def dv(s, ee):
        a = max(0, s - B); z = min(L, ee - B + 1)
        called = (deep[a:z] > 0) & (ordc[a:z] > 0)
        n = int(called.sum()); return round(1000.0 * int((called & (deep[a:z] != ordc[a:z])).sum()) / n, 3) if n else None
    rec["deep_vs_ordinary_per_kb_inside"] = dv(first, last)
    rec["deep_vs_ordinary_per_kb_left_flank_20kb"] = dv(first - 20000, first - 1)
    rec["deep_vs_ordinary_per_kb_right_flank_20kb"] = dv(last + 1, last + 20000)
    # secondary sliding-window
    BIN = 5000
    edges = np.arange(b0, e0 + 2, BIN)
    d1pos = p38
    prof = []
    cb = np.where(H[:, blk].mean(1) >= 0.5, alt, ref); co = np.where(H[:, ordf].mean(1) >= 0.5, alt, ref)
    for s0, t0 in zip(edges[:-1], edges[1:]):
        ncall = int(((p38 >= s0) & (p38 < t0) & (w["den_ref"] > 0)).sum())
        m = (pos >= s0) & (pos < t0)
        dbo = int((cb[m] != co[m]).sum())
        prof.append(10000.0 * dbo / ncall if ncall >= 1500 else np.nan)
    prof = np.array(prof)
    sm = np.array([np.nanmean(prof[max(0, k - 1):k + 2]) for k in range(len(prof))])
    core_bins = [k for k in range(len(prof)) if edges[k + 1] > b and edges[k] < e + 1]
    outer = [k for k in range(len(prof)) if edges[k + 1] <= b0 + 100000 or edges[k] >= e0 - 100000]
    cs = np.nanmedian(prof[core_bins]); bg = np.nanmedian(prof[outer]); thr = bg + 0.5 * (cs - bg)
    def walk(side):
        rng = range(min(core_bins) - 1, -1, -1) if side == "L" else range(max(core_bins) + 1, len(prof))
        low = []
        for k in rng:
            v = sm[k]
            if v != v: continue
            if v < thr:
                low.append(k)
                if len(low) >= 2: return low[0], False
            else: low = []
        return (0 if side == "L" else len(prof) - 1), True
    kl, cL = walk("L"); kr, cR = walk("R")
    ws = int(edges[kl]) if not cL else int(edges[min(core_bins)])
    we = int(edges[kr + 1]) if not cR else int(edges[max(core_bins) + 1])
    # window method: span from breakpoint bin edges; use left breakpoint = end of first low bin
    rec["sliding_window_start_hg38"] = ws; rec["sliding_window_end_hg38"] = we
    rec["sliding_window_length_kb"] = round((we - ws) / 1000, 1)
    rec["sliding_window_left_censored"] = bool(cL); rec["sliding_window_right_censored"] = bool(cR)
    rec["split_den_apecal_Ma_all"] = float(den[nm]["split_den_apecal_Ma_all"])
    rec["ape_checked_age_Ma"] = float(ape[nm]["age_ape_cal_mean_Ma"])
    rec["previous_step2_afr_tract_kb"] = den[nm]["s2_afr_tract_kb"]
    rows.append(rec)
    profiles[nm] = prof.tolist()

with open(O + "two_waves_lengths_34.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); wr.writeheader(); wr.writerows(rows)
json.dump(profiles, open(O + "scratch/sliding_profiles.json", "w"))
for r in rows:
    print(r["n"], r["id"][16:], r["length_kb"], r["midpoint_length_kb"], r["decode2019_cM"], r["pyrhoYRI_cM"], r["length_age_years_decode"], r["length_age_years_pyrho"], "split", r["split_den_apecal_Ma_all"], "sw", r["sliding_window_length_kb"], r["papuan_shared"])
