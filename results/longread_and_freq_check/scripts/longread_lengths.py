#!/usr/bin/env python3
"""GD-85 Part A: unbroken length of the 34 Denisovan-looking stretches in phased long-read African haplotypes
(HPRC Release 2, Minigraph-Cactus v2.1 pgbi GRCh38 VCF, slices of core +/-250 kb) vs the short-read (gnomAD HGDP+1kGP)
lengths in traits_and_two_waves/two_waves_lengths_34.tsv. Same per-SNP rule as partB_two_waves.py.
UNTESTED HYPOTHESIS WORK. Single-threaded."""
import gzip, json, csv, collections, numpy as np
G = "/workspace/ghost-dna/catalog/"; O = G + "longread_and_freq_check/"; SC = O + "scratch/"
CODE = {"A": 65, "C": 67, "G": 71, "T": 84}
meta = {r["sample_id"]: r["population_abbreviation"] for r in csv.DictReader(open(G + "hprc_and_abba_baba/ref/hprc_release2_sample_metadata.csv"))}
AFR = {"ACB", "ASW", "ESN", "GWD", "LWK", "MSL", "YRI", "ASL", "MKK"}
gs = json.load(open(G + "denisovan_origin/windows/samples.json")); gidx = {s: i for i, s in enumerate(gs)}

def clusters(ps, gap=5000):
    out = []; cur = []
    for i, p in enumerate(ps):
        if cur and p - ps[cur[-1]] > gap: out.append(cur); cur = []
        cur.append(i)
    if cur: out.append(cur)
    return out

def tract(mkpos, allpos, b, e, B, E):
    if len(mkpos) == 0: return None
    cl = clusters(list(mkpos), 5000)
    core_cl = [cc for cc in cl if any(b <= mkpos[i] <= e for i in cc)]
    if not core_cl: return None
    main = max(core_cl, key=len)
    first, last = int(mkpos[main[0]]), int(mkpos[main[-1]])
    left_next = int(allpos[allpos < first].max()) if (allpos < first).any() else first
    right_next = int(allpos[allpos > last].min()) if (allpos > last).any() else last
    return dict(start=first, end=last, n_markers=len(main), length_kb=(last - first + 1) / 1000,
                midpoint_kb=((last + right_next) // 2 - (left_next + first) // 2 + 1) / 1000,
                left_censored=bool(first - B < 5000), right_censored=bool(E - last < 5000))

def load_slice(nm):
    lines = gzip.open(SC + "hprc_%s.vcf.gz" % nm, "rt").read().split("\n")
    S = [x for x in lines if x.startswith("#CHROM")][0].split("\t")[9:]
    pos = []; ref = []; alt = []; GT = []; skipped = collections.Counter()
    for l in lines:
        if not l or l.startswith("#"): continue
        f = l.split("\t")
        if len(f[3]) != 1: skipped["ref_not_1bp"] += 1; continue
        alts = f[4].split(",")
        if any(len(a) != 1 or a not in CODE for a in alts) or f[3] not in CODE: skipped["not_snv"] += 1; continue
        g = []
        for x in f[9:]:
            for y in x.split(":")[0].replace("/", "|").split("|"):
                g.append(-1 if y == "." else int(y))
        pos.append(int(f[1])); ref.append(f[3]); alt.append(alts); GT.append(g)
    return S, np.array(pos), ref, alt, np.array(GT, np.int8), skipped

def alleles(ref, alt, GT):
    """per haplotype base code (0 = missing)"""
    A = np.zeros(GT.shape, np.int16)
    A[GT == 0] = np.repeat(np.array([CODE[r] for r in ref])[:, None], GT.shape[1], 1)[GT == 0]
    for ai in range(max(len(a) for a in alt)):
        code = np.array([CODE[a[ai]] if ai < len(a) else 0 for a in alt])
        m = GT == ai + 1
        A[m] = np.repeat(code[:, None], GT.shape[1], 1)[m]
    return A

def shortread_length(nm, keep_haps=None, pad=150000):
    """exact copy of the primary per-SNP method in traits_and_two_waves/partB_two_waves.py (sequential overwrite at duplicate positions)"""
    import sys
    sys.path.insert(0, G + "denisovan_origin/trees"); import build_seqs as BS
    w = dict(np.load(G + "denisovan_origin/windows/%s.npz" % nm)); c = dict(np.load(G + "denisovan_origin/scratch/step34/core_%s.npz" % nm))
    b, e = int(w["b38"]), int(w["e38"]); B = b - pad; E = e + pad; L = E - B + 1
    p38 = BS.AD.map19to38(w["den_pos19"], w["blocks19"])
    refseq = np.zeros(L, np.int16); ok = (p38 >= B) & (p38 <= E); refseq[p38[ok] - B] = w["den_ref"][ok]
    H = np.unpackbits(w["H"], axis=1)[:, :8182]
    ref = np.array([CODE.get(str(x), 0) for x in w["ref"]]); alt = np.array([CODE.get(str(x), 0) for x in w["alt"]])
    AL = np.where(H == 1, alt[:, None], ref[:, None]).astype(np.int16)
    pos = w["pos"]; idx = pos - B; inr = (idx >= 0) & (idx < L)
    blk = c["blk_full"].copy(); ordf = c["ord_full"].copy()
    if keep_haps is not None: blk &= keep_haps; ordf &= keep_haps
    def cons(mask):
        s = refseq.copy(); fr = (AL[:, mask] == alt[:, None]).mean(1)
        ii = idx[inr]; s[ii] = np.where(fr[inr] >= 0.5, alt[inr], ref[inr]); return s
    deep = cons(blk); ordc = cons(ordf)
    mk = []
    for k, p in enumerate(pos):
        j = p - B
        if j < 0 or j >= L or not (B <= p <= E): continue
        if not (deep[j] > 0 and ordc[j] > 0 and deep[j] != ordc[j]): continue
        mk.append(k)
    mkpos = pos[mk]
    inwin = (pos >= B) & (pos <= E)
    t = tract(mkpos, pos[inwin], b, e, B, E)
    return t, int(blk.sum()), int(ordf.sum())

rows = list(csv.DictReader(open(G + "traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t"))
cat = {r["id"]: r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t")}
out = []; val = []
for r in rows:
    nm = r["id"]; b = int(r["hg38_core_start"]); e = int(r["hg38_core_end"])
    c = dict(np.load(G + "denisovan_origin/scratch/step34/core_%s.npz" % nm)); w = dict(np.load(G + "denisovan_origin/windows/%s.npz" % nm))
    S, pos, ref, alt, GT, skipped = load_slice(nm)
    A = alleles(ref, alt, GT); nh = A.shape[1]
    afr = np.repeat(np.array([meta[s] in AFR for s in S]), 2)
    # --- carriers by diagnostic-site rule (>=70% deep letters, more deep than ordinary letters)
    d = c["diag"]; dp = c["pos"][d].astype(int); wp = {int(p): k for k, p in enumerate(w["pos"])}
    hp = {int(p): k for k, p in enumerate(pos)}
    M = np.zeros((len(dp), nh), bool); Oo = np.zeros((len(dp), nh), bool)
    for j, p in enumerate(dp):
        k = wp.get(p)
        if k is None: continue
        rb = str(w["ref"][k])
        if p in hp:
            kk = hp[p]
            if ref[kk] != rb: continue
            alle = A[kk]
        else:
            alle = np.full(nh, CODE[rb])
        M[j] = alle == c["blk_al"][d][j]; Oo[j] = alle == c["ord_al"][d][j]
    n_ok = np.maximum((M | Oo).sum(0), 1)
    mb = M.sum(0) / n_ok; mo = Oo.sum(0) / n_ok
    car = (mb >= 0.7) & (mb > mo)
    deep = car & afr
    ordi = afr & ~car & (mo >= 0.7)
    # --- validation against short-read labels on shared samples (orientation-free: per-person carrier counts)
    shared = [s for s in S if s in gidx]
    per_person_lr = {}; per_person_sr = {}
    for s in shared:
        si = S.index(s); i = gidx[s]
        per_person_lr[s] = int(deep[2 * si]) + int(deep[2 * si + 1])
        per_person_sr[s] = int(c["blk_full"][2 * i]) + int(c["blk_full"][2 * i + 1])
    both = sum(min(per_person_lr[s], per_person_sr[s]) for s in shared)
    only_lr = sum(max(0, per_person_lr[s] - per_person_sr[s]) for s in shared)
    only_sr = sum(max(0, per_person_sr[s] - per_person_lr[s]) for s in shared)
    # --- long-read tract, +/-150 kb (same as short-read method) and +/-250 kb
    res = {}
    for pad in (150000, 250000):
        B = b - pad; E = e + pad; inwin = (pos >= B) & (pos <= E) & (A > 0).any(1)
        # majority base per group
        def maj(mask):
            X = A[:, mask]
            outm = np.zeros(len(pos), np.int16)
            best = np.zeros(len(pos)); 
            for code in (65, 67, 71, 84):
                fr = ((X == code) & (X > 0)).sum(1) / np.maximum((X > 0).sum(1), 1)
                upd = (fr >= 0.5) & (fr > best)
                outm = np.where(upd, code, outm); best = np.where(upd, fr, best)
            # ties / no majority -> 0 ; also require called in majority of haplotypes
            called = (X > 0).mean(1) if mask.sum() else np.zeros(len(pos))
            outm[called < 0.5] = 0
            return outm
        md = maj(deep); moo = maj(ordi)
        mk = inwin & (md > 0) & (moo > 0) & (md != moo)
        res[pad] = tract(pos[mk], pos[inwin], b, e, B, E)
        res[(pad, "nmk")] = int(mk.sum())
    sr_all, nb, no = shortread_length(nm)
    keep = np.zeros(8182, bool)
    for s in shared:
        i = gidx[s]; keep[2 * i] = keep[2 * i + 1] = True
    sr_sub, nb2, no2 = shortread_length(nm, keep)
    dd = float(cat[nm]["d_blk_ord"]); ff = float(cat[nm]["f_blk_afr"])
    L150 = res[150000]; L250 = res[250000]
    rec = dict(n=r["n"], id=nm, locus=nm[16:], genes=r["genes"], d_blk_ord=dd, f_blk_afr=ff,
               ultra_deep_ge34_15=dd >= 34.15, in_10_15pct_band=(0.10 <= ff <= 0.15),
               shortread_length_kb=float(r["length_kb"]), shortread_recomputed_kb=round(sr_all["length_kb"], 3),
               shortread_HPRCshared_subset_kb=round(sr_sub["length_kb"], 3) if sr_sub else None,
               n_deep_haps_shortread=nb, n_deep_haps_shortread_subset=nb2,
               hprc_afr_haps=int(afr.sum()), hprc_afr_carrier_haps=int(deep.sum()), hprc_afr_ordinary_haps=int(ordi.sum()),
               hprc_nonafr_carrier_haps=int((car & ~afr).sum()), n_diag_sites=int(d.sum()),
               shared_samples=len(shared), carrier_haps_agree=both, carrier_haps_longread_only=only_lr, carrier_haps_shortread_only=only_sr,
               longread_length_kb_150kb_window=round(L150["length_kb"], 3) if L150 else None,
               longread_length_kb_250kb_window=round(L250["length_kb"], 3) if L250 else None,
               longread_midpoint_kb_250kb_window=round(L250["midpoint_kb"], 3) if L250 else None,
               longread_markers_in_tract=L250["n_markers"] if L250 else 0,
               longread_tract_start_hg38=L250["start"] if L250 else None, longread_tract_end_hg38=L250["end"] if L250 else None,
               longread_left_censored=L250["left_censored"] if L250 else None, longread_right_censored=L250["right_censored"] if L250 else None,
               shortread_tract_start_hg38=r["tract_start_hg38"], shortread_tract_end_hg38=r["tract_end_hg38"],
               hprc_snvs_in_slice=len(pos), hprc_records_skipped=json.dumps(dict(skipped)))
    lr = rec["longread_length_kb_250kb_window"]
    rec["ratio_longread_over_shortread"] = round(lr / rec["shortread_length_kb"], 3) if lr else None
    rec["ratio_longread_over_shortread_subset"] = round(lr / rec["shortread_HPRCshared_subset_kb"], 3) if lr and rec["shortread_HPRCshared_subset_kb"] else None
    out.append(rec)
    print(rec["locus"], "SR", rec["shortread_length_kb"], "SRre", rec["shortread_recomputed_kb"], "SRsub", rec["shortread_HPRCshared_subset_kb"],
          "| LR150", rec["longread_length_kb_150kb_window"], "LR250", lr, "ratio", rec["ratio_longread_over_shortread"],
          "| carriers", rec["hprc_afr_carrier_haps"], "agree", both, "LRonly", only_lr, "SRonly", only_sr, flush=True)

with open(O + "longread_lengths_34.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); wr.writeheader(); wr.writerows(out)
