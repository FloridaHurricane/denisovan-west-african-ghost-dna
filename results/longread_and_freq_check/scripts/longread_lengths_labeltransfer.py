#!/usr/bin/env python3
"""GD-85 Part A control: long-read lengths using the SAME people AND the SAME deep/ordinary labels as the short-read data.
For each shared person, the short-read deep/ordinary labels (blk_full / ord_full) are transferred to that person's two
long-read haplotypes by best genotype match across the core +/-150 kb (orientation-free). Then the same per-SNP tract rule.
Also: short-read lengths on the shared subset, and a check that the transfer is unambiguous. UNTESTED HYPOTHESIS WORK."""
import sys, csv, json, numpy as np
src = open("/workspace/ghost-dna/catalog/longread_and_freq_check/longread_lengths.py").read().split("rows = list(csv.DictReader")[0]
exec(src)
rows = list(csv.DictReader(open(O + "longread_lengths_34.tsv"), delimiter="\t"))
res = {}
for r in rows:
    nm = r["id"]; b = int(r["shortread_tract_start_hg38"]) * 0
    c = dict(np.load(G + "denisovan_origin/scratch/step34/core_%s.npz" % nm)); w = dict(np.load(G + "denisovan_origin/windows/%s.npz" % nm))
    b, e = int(w["b38"]), int(w["e38"]); B = b - 150000; E = e + 150000
    S, pos, ref, alt, GT, skipped = load_slice(nm)
    A = alleles(ref, alt, GT); nh = A.shape[1]
    H = np.unpackbits(w["H"], axis=1)[:, :8182]
    sref = np.array([CODE.get(str(x), 0) for x in w["ref"]]); salt = np.array([CODE.get(str(x), 0) for x in w["alt"]])
    AL = np.where(H == 1, salt[:, None], sref[:, None]).astype(np.int16)
    wp = {}
    for k, p in enumerate(w["pos"]): wp.setdefault(int(p), []).append(k)
    # match sites: HPRC SNV rows that are in the short-read window table with same ref & alt
    pairs = []
    for k, p in enumerate(pos):
        if not (B <= p <= E) or len(alt[k]) != 1: continue
        for kk in wp.get(int(p), []):
            if str(w["ref"][kk]) == ref[k] and str(w["alt"][kk]) == alt[k][0]: pairs.append((k, kk)); break
    hk = np.array([p[0] for p in pairs]); wk = np.array([p[1] for p in pairs])
    deep_lr = np.zeros(nh, bool); ord_lr = np.zeros(nh, bool); amb = 0; nshared = 0
    for si, s in enumerate(S):
        if s not in gidx: continue
        i = gidx[s]; nshared += 1
        L0 = A[hk, 2 * si]; L1 = A[hk, 2 * si + 1]; S0 = AL[wk, 2 * i]; S1 = AL[wk, 2 * i + 1]
        ok0 = L0 > 0; ok1 = L1 > 0
        same = ((L0 == S0) & ok0).sum() + ((L1 == S1) & ok1).sum()
        swap = ((L0 == S1) & ok0).sum() + ((L1 == S0) & ok1).sum()
        if same == swap: amb += 1
        m0, m1 = (2 * si, 2 * si + 1) if same >= swap else (2 * si + 1, 2 * si)
        if c["blk_full"][2 * i]: deep_lr[m0] = True
        if c["blk_full"][2 * i + 1]: deep_lr[m1] = True
        if c["ord_full"][2 * i]: ord_lr[m0] = True
        if c["ord_full"][2 * i + 1]: ord_lr[m1] = True
    out = {}
    for pad in (150000, 250000):
        BB = b - pad; EE = e + pad; inwin = (pos >= BB) & (pos <= EE)
        def maj(mask):
            X = A[:, mask]; fd = np.zeros(len(pos))
            # biallelic-style: use fraction of haplotypes carrying the ALT of that row (first alt), like the short-read code
            altc = np.array([CODE[a[0]] for a in alt]); refc = np.array([CODE[x] for x in ref])
            fr = (X == altc[:, None]).mean(1)
            return np.where(fr >= 0.5, altc, refc)
        md = maj(deep_lr); mo = maj(ord_lr)
        mk = inwin & (md > 0) & (mo > 0) & (md != mo)
        out[pad] = tract(pos[mk], pos[inwin], b, e, BB, EE)
    res[nm] = dict(n_shared_samples=nshared, n_ambiguous_orientation=amb, n_deep_lr=int(deep_lr.sum()), n_ord_lr=int(ord_lr.sum()),
                   lr_labeltransfer_kb_150=round(out[150000]["length_kb"], 3) if out[150000] else None,
                   lr_labeltransfer_kb_250=round(out[250000]["length_kb"], 3) if out[250000] else None,
                   lr_labeltransfer_start=out[150000]["start"] if out[150000] else None, lr_labeltransfer_end=out[150000]["end"] if out[150000] else None,
                   lr_labeltransfer_left_censored=out[250000]["left_censored"] if out[250000] else None,
                   lr_labeltransfer_right_censored=out[250000]["right_censored"] if out[250000] else None)
    print(nm[16:], res[nm], "SRsub", r["shortread_HPRCshared_subset_kb"], "LRcarrier", r["longread_length_kb_250kb_window"], flush=True)
json.dump(res, open(SC + "labeltransfer.json", "w"), indent=1)
