#!/usr/bin/env python3
"""GD-74 Task 2: exact breakpoints and unbroken length of the deep-African (+Ballito Bay +Papuan +Altai Denisovan) matching
stretch at chr13 (hg19 105,866,000) and chr10 Block D, from data already on disk (gnomAD HGDP+1kGP haplotypes, Altai Denisovan
all-sites, EPO chimp/ape ancestor) plus Ballito Bay A reads streamed over the flanks. hg38 coordinates. UNTESTED HYPOTHESIS WORK."""
import sys, json, csv, numpy as np, pyBigWig
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
import build_seqs as BS
G = "/workspace/ghost-dna/"; O = G + "catalog/hprc_and_abba_baba/"; SC = O + "scratch/"
BASES = np.array([65, 67, 71, 84]); PAD = 150000; GEN = 29.0
LOCI = {"chr13_105866000": "20kb_afr10_ge42_chr13_105866000", "chr10_66426000": "34kb_afr10_ge50_chr10_66426000"}
bw = pyBigWig.open(G + "catalog/followup5/maps/decode2019_recombAvg_hg38.bw")
def pyrho(ch):
    arr = []
    for l in open(G + "catalog/followup5/maps/hg38/YRI/YRI_recombination_map_hg38_chr_%s.bed" % ch):
        if l.startswith("#"): continue
        t = l.split(); arr.append((int(t[1]), int(t[2]), float(t[3])))
    return np.array(arr)
def cm_decode(ch, s, e):
    v = bw.values("chr" + ch, int(s), int(e), numpy=True); return float(np.nansum(v)) / 1e6 * 100 / 100  # cM/Mb * Mb
def cm_pyrho(ch, s, e):
    a = pyrho(ch); m = (a[:, 1] > s) & (a[:, 0] < e)
    ov = np.minimum(a[m, 1], e) - np.maximum(a[m, 0], s)
    return float((a[m, 2] * ov).sum()) * 100.0

def load(st):
    nm = LOCI[st]
    w = dict(np.load(BS.O + "windows/%s.npz" % nm)); c = dict(np.load(BS.SC + "core_%s.npz" % nm))
    ch = str(w["ch"]); b = int(w["b38"]); e = int(w["e38"]); b0 = int(w["b0"])
    B = b - PAD; E = e + PAD; L = E - B + 1
    p38 = BS.AD.map19to38(w["den_pos19"], w["blocks19"])
    refseq = np.zeros(L, np.int16); ok = (p38 >= B) & (p38 <= E); refseq[p38[ok] - B] = w["den_ref"][ok]
    H = np.unpackbits(w["H"], axis=1)[:, :len(BS.POP)]
    ref = np.array([BS.AD.CODE.get(str(x), 0) for x in w["ref"]]); alt = np.array([BS.AD.CODE.get(str(x), 0) for x in w["alt"]])
    AL = np.where(H == 1, alt[:, None], ref[:, None]).astype(np.int16)
    pos = w["pos"]; idx = pos - B; inr = (idx >= 0) & (idx < L)
    blk = c["blk_full"]; ordf = c["ord_full"]
    def cons(mask):
        s = refseq.copy(); f = (AL[:, mask] == alt[:, None]).mean(1)
        ii = idx[inr]; s[ii] = np.where(f[inr] >= 0.5, alt[inr], ref[inr]); return s
    deep = cons(blk); ordc = cons(ordf)
    d = c["diag"]; Hd = np.unpackbits(c["Hall"], axis=1)[:, :len(BS.POP)][d]
    Ad = np.where(Hd == 1, c["alt"][d][:, None], c["ref"][d][:, None])
    mbh = (Ad == c["blk_al"][d][:, None]).mean(0); moh = (Ad == c["ord_al"][d][:, None]).mean(0)
    pc = (mbh >= 0.7) & (mbh > moh) & BS.OCN
    pap = cons(pc) if pc.sum() else None
    d1f, d2f, gqf = BS.AD.den_arrays(w, int(w["e0"]) - b0 + 1, b0)
    dp = np.arange(b0, b0 + len(d1f)); sel = (dp >= B) & (dp <= E)
    den1 = np.zeros(L, np.int16); den2 = np.zeros(L, np.int16)
    den1[dp[sel] - B] = d1f[sel]; den2[dp[sel] - B] = d2f[sel]
    bb = dict(np.load(SC + "ballito_flank_%s.npz" % nm))
    bcnt = {int(p): cc for p, cc in zip(bb["pos38"], bb["cnt"])}
    # per-SNP table
    snp = []
    for k, p in enumerate(pos):
        j = p - B
        if j < 0 or j >= L or not (B <= p <= E): continue
        if not (deep[j] > 0 and ordc[j] > 0 and deep[j] != ordc[j]): continue
        A = AL[k]; fbd = float((A[blk] == deep[j]).mean()); fod = float((A[ordf] == deep[j]).mean())
        dd = [int(d1f_x) for d1f_x in (den1[j], den2[j])]
        if dd[0] <= 0 and dd[1] <= 0: den_state = "uncalled"
        elif deep[j] in dd: den_state = "deep"
        elif ordc[j] in dd: den_state = "ordinary"
        else: den_state = "other"
        if pap is None: pap_state = "no Papuan carriers"
        elif pap[j] <= 0: pap_state = "uncalled"
        else: pap_state = "deep" if pap[j] == deep[j] else ("ordinary" if pap[j] == ordc[j] else "other")
        cc = bcnt.get(int(p)); dep = int(cc.sum()) if cc is not None else 0
        if dep >= 3:
            fd = cc[np.where(BASES == deep[j])[0][0]] / dep; fo = cc[np.where(BASES == ordc[j])[0][0]] / dep
            bal_state = "deep" if fd >= 0.7 else ("ordinary" if fo >= 0.7 else "mixed")
        else: bal_state = "low depth"; fd = np.nan
        snp.append(dict(pos38=int(p), rel_to_core_start=int(p - b), in_core=bool(b <= p <= e), deep_allele=chr(deep[j]), ordinary_allele=chr(ordc[j]),
                        freq_deep_allele_in_deep_group=round(fbd, 3), freq_deep_allele_in_ordinary_group=round(fod, 3),
                        strong_marker=bool(fbd >= 0.8 and fod <= 0.2), denisovan=den_state, papuan=pap_state,
                        ballito=bal_state, ballito_depth=dep, ballito_deep_frac=None if fd != fd else round(float(fd), 3)))
    return dict(st=st, nm=nm, ch=ch, b=b, e=e, B=B, E=E, L=L, deep=deep, ordc=ordc, pap=pap, den1=den1, den2=den2, refseq=refseq,
                snp=snp, pos=pos, idx=idx, npap=int(pc.sum()), nblk=int(blk.sum()), nord=int(ordf.sum()))

def clusters(snps, gap=5000):
    out = []; cur = []
    for s in snps:
        if cur and s["pos38"] - cur[-1]["pos38"] > gap: out.append(cur); cur = []
        cur.append(s)
    if cur: out.append(cur)
    return out

def divergence(D, x, y, s, e, den=False):
    """differences per kb of called bases between sequences x and y over hg38 [s,e]"""
    B = D["B"]; a = max(0, s - B); z = min(D["L"], e - B + 1)
    if z <= a: return None, 0
    if den:
        d1 = D["den1"][a:z]; d2 = D["den2"][a:z]; xx = x[a:z]
        called = ((d1 > 0) | (d2 > 0)) & (xx > 0)
        diff = called & ~((d1 == xx) | (d2 == xx))
    else:
        xx = x[a:z]; yy = y[a:z]; called = (xx > 0) & (yy > 0); diff = called & (xx != yy)
    n = int(called.sum()); return (1000.0 * int(diff.sum()) / n if n else None), n

RES = {}; tables = {}
for st in LOCI:
    D = load(st); ch = D["ch"]; b = D["b"]; e = D["e"]
    snp = D["snp"]
    # marker = deep-group consensus differs from ordinary-group consensus (both groups called)
    strong = list(snp)
    cl = clusters(strong, 5000)
    core_cl = [c for c in cl if any(s["in_core"] for s in c)]
    main = max(core_cl, key=len)
    first = main[0]["pos38"]; last = main[-1]["pos38"]
    # outer bounds: nearest deep-vs-ordinary marker (any strength) outside the main cluster that is not a deep marker continuation,
    # and nearest site where Denisovan (either allele) differs from the deep consensus
    outer_left_marker = max([s["pos38"] for s in snp if s["pos38"] < first and s not in main], default=None)
    outer_right_marker = min([s["pos38"] for s in snp if s["pos38"] > last and s not in main], default=None)
    L_ = D["L"]; B = D["B"]; deep = D["deep"]
    dmis = []
    for j in range(L_):
        d1 = D["den1"][j]; d2 = D["den2"][j]
        if (d1 > 0 or d2 > 0) and deep[j] > 0 and not (d1 == deep[j] or d2 == deep[j]): dmis.append(B + j)
    dmis = np.array(dmis)
    den_left = int(dmis[dmis < first].max()) if (dmis < first).any() else None
    den_right = int(dmis[dmis > last].min()) if (dmis > last).any() else None
    pmis = []
    if D["pap"] is not None:
        pap = D["pap"]
        for j in range(L_):
            if pap[j] > 0 and deep[j] > 0 and pap[j] != deep[j]: pmis.append(B + j)
    pmis = np.array(pmis) if pmis else np.array([], int)
    pap_left = int(pmis[pmis < first].max()) if len(pmis) and (pmis < first).any() else None
    pap_right = int(pmis[pmis > last].min()) if len(pmis) and (pmis > last).any() else None
    # shared tract = marker span; outer bracket
    span_bp = last - first + 1
    # Ballito / Denisovan / Papuan support inside main cluster
    def support(key):
        vals = [s[key] for s in main]
        return {v: vals.count(v) for v in sorted(set(vals))}
    r = dict(locus=st, chrom="chr" + ch, core_hg38=[b, e], n_deep_haps=D["nblk"], n_ordinary_haps=D["nord"], n_papuan_carrier_haps=D["npap"],
             n_deep_vs_ordinary_marker_sites_in_window=len(snp), n_strong_markers=len(strong),
             strong_marker_clusters=[dict(start=c[0]["pos38"], end=c[-1]["pos38"], n=len(c),
                                          denisovan=({v: [s["denisovan"] for s in c].count(v) for v in set(s["denisovan"] for s in c)}),
                                          ballito=({v: [s["ballito"] for s in c].count(v) for v in set(s["ballito"] for s in c)}),
                                          papuan=({v: [s["papuan"] for s in c].count(v) for v in set(s["papuan"] for s in c)})) for c in cl],
             main_cluster_first_marker=first, main_cluster_last_marker=last, marker_span_bp=span_bp, n_markers_main=len(main),
             support_in_main_cluster=dict(denisovan=support("denisovan"), ballito=support("ballito"), papuan=support("papuan")),
             outer_left_deep_marker_before=outer_left_marker, outer_right_deep_marker_after=outer_right_marker,
             denisovan_mismatch_nearest_left=den_left, denisovan_mismatch_nearest_right=den_right,
             papuan_mismatch_nearest_left=pap_left, papuan_mismatch_nearest_right=pap_right)
    # breakpoint intervals
    left_outer = max([x for x in (den_left, pap_left) if x is not None], default=None)
    right_outer = min([x for x in (den_right, pap_right) if x is not None], default=None)
    r["left_breakpoint_interval_hg38"] = [left_outer, first]; r["right_breakpoint_interval_hg38"] = [last, right_outer]
    # lengths
    lens = {"marker_span": (first, last)}
    if left_outer is not None and right_outer is not None:
        lens["outer_bracket_mismatch_to_mismatch"] = (left_outer, right_outer)
        lens["midpoint_estimate"] = ((left_outer + first) // 2, (last + right_outer) // 2)
    r["lengths"] = {}
    for k, (s, ee) in lens.items():
        bp = ee - s + 1
        cd = cm_decode(ch, s, ee + 1); cp = cm_pyrho(ch, s, ee + 1)
        ent = dict(start_hg38=int(s), end_hg38=int(ee), length_bp=int(bp), length_kb=round(bp / 1000, 3),
                   decode2019_cM=round(cd, 5), pyrhoYRI_cM=round(cp, 5),
                   decode_mean_cM_per_Mb=round(cd / bp * 1e6, 3), pyrho_mean_cM_per_Mb=round(cp / bp * 1e6, 3))
        for mp, cm in (("decode", cd), ("pyrho", cp)):
            M = cm / 100.0
            t = 1.0 / M if M > 0 else None
            ent["expected_age_gen_%s" % mp] = round(t, 0) if t else None
            ent["expected_age_years_%s_at29y" % mp] = round(t * GEN, 0) if t else None
        r["lengths"][k] = ent
    # divergence inside vs flanks (20 kb just outside marker span), per kb
    fl = 20000
    dv = {}
    for name, (x, y, den) in {"deep_vs_denisovan": (deep, None, True), "deep_vs_ordinary": (deep, D["ordc"], False),
                              "ordinary_vs_denisovan": (D["ordc"], None, True)}.items():
        ins = divergence(D, x, y, first, last, den)
        lf = divergence(D, x, y, first - fl, first - 1, den); rf = divergence(D, x, y, last + 1, last + fl, den)
        dv[name] = dict(inside_per_kb=None if ins[0] is None else round(ins[0], 3), inside_called_bp=ins[1],
                        left_flank_20kb_per_kb=None if lf[0] is None else round(lf[0], 3), right_flank_20kb_per_kb=None if rf[0] is None else round(rf[0], 3))
    if D["pap"] is not None:
        ins = divergence(D, deep, D["pap"], first, last); lf = divergence(D, deep, D["pap"], first - fl, first - 1); rf = divergence(D, deep, D["pap"], last + 1, last + fl)
        dv["deep_vs_papuan"] = dict(inside_per_kb=round(ins[0], 3), inside_called_bp=ins[1], left_flank_20kb_per_kb=round(lf[0], 3), right_flank_20kb_per_kb=round(rf[0], 3))
    r["divergence"] = dv
    RES[st] = r
    tables[st] = (D, main)

# ---------- write per-SNP and window tables ----------
for st, (D, main) in tables.items():
    with open(O + "task2_persnp_markers_%s.tsv" % st, "w") as f:
        keys = list(D["snp"][0]); w = csv.DictWriter(f, fieldnames=keys + ["in_main_cluster"], delimiter="\t"); w.writeheader()
        ms = set(s["pos38"] for s in main)
        for s in D["snp"]: w.writerow(dict(s, in_main_cluster=s["pos38"] in ms))
    rows = []
    for W in (1000, 5000):
        b = D["b"]; B = D["B"]
        for s0 in range(D["B"], D["E"], W):
            e0 = min(s0 + W - 1, D["E"])
            if s0 < b - PAD or s0 > D["e"] + PAD: continue
            mk = [s for s in D["snp"] if s0 <= s["pos38"] <= e0]
            dd = divergence(D, D["deep"], None, s0, e0, True); do = divergence(D, D["deep"], D["ordc"], s0, e0)
            dp = divergence(D, D["deep"], D["pap"], s0, e0) if D["pap"] is not None else (None, 0)
            bal = [s["ballito"] for s in mk if s["ballito"] in ("deep", "ordinary", "mixed")]
            rows.append(dict(window_bp=W, start_hg38=s0, end_hg38=e0, rel_start=s0 - b, n_deep_vs_ordinary_markers=len(mk),
                             n_strong_markers=sum(s["strong_marker"] for s in mk),
                             markers_denisovan_deep=sum(s["denisovan"] == "deep" for s in mk), markers_ballito_deep=sum(s["ballito"] == "deep" for s in mk),
                             markers_ballito_called=len(bal), markers_papuan_deep=sum(s["papuan"] == "deep" for s in mk),
                             deep_vs_denisovan_per_kb=None if dd[0] is None else round(dd[0], 3),
                             deep_vs_ordinary_per_kb=None if do[0] is None else round(do[0], 3),
                             deep_vs_papuan_per_kb=None if dp[0] is None else round(dp[0], 3),
                             decode_cM_per_Mb=round(cm_decode(D["ch"], s0, e0 + 1) / (e0 - s0 + 1) * 1e6, 3)))
    with open(O + "task2_windows_%s.tsv" % st, "w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t"); w.writeheader(); w.writerows(rows)
json.dump(RES, open(O + "task2_tract_lengths.json", "w"), indent=1, default=str)
for st, r in RES.items():
    print(json.dumps(r, indent=1, default=str))
