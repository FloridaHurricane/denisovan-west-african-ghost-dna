#!/usr/bin/env python3
"""GD-63: build per-stretch core tables (African deep 'blk' vs ordinary 'ord' groups exactly as in Test #1, diagnostic sites,
archaic genotypes, ancient/Neanderthal read counts, population labels). UNTESTED HYPOTHESIS WORK. Single-threaded."""
import sys, os, csv, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin")
import analyze_denisovan_origin as A
O = A.O; SC = O + "scratch/step34/"
CODE = A.CODE
samples = A.samples
Y = A.Y
meta = {}; libtype = {}
for l in list(open(Y + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t")
    for k in (t[0], t[1].split(".", 1)[1] if "." in t[1] else t[1]): meta[k] = ("HGDP", t[8], t[5], t[4])
ped = {}
for l in list(open(Y + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = (t[5], t[6])
lab = []
for s in samples:
    if s in meta: lab.append(meta[s])
    elif s in ped: lab.append(("1KG", ped[s][1], ped[s][0], ""))
    else: lab.append(("?", "?", "?", ""))
json.dump(lab, open(SC + "sample_labels.json", "w"))
prev = {r["id"]: r for r in csv.DictReader(open(O + "denisovan_origin_34.tsv"), delimiter="\t")}
def arch_at(pos19_all, gt, gq, p19):
    """map archaic calls (hg19) onto window sites; returns allele codes per chromosome (n,2), -1 missing"""
    idx = {int(p): i for i, p in enumerate(pos19_all)}
    out = np.full((len(p19), 2), -1, np.int16); q = np.full(len(p19), -1, np.float32)
    for j, p in enumerate(p19):
        i = idx.get(int(p))
        if i is not None: out[j] = gt[i]; q[j] = gq[i]
    return out, q
for nm in A.apc:
    out = SC + "core_%s.npz" % nm
    w = dict(np.load(O + "windows/%s.npz" % nm))
    b, e = int(w["b38"]), int(w["e38"]); L = e - b + 1
    Hall = np.unpackbits(w["H"], axis=1)[:, :2 * len(samples)].astype(np.int8)
    wa, H = A.load(nm); g, core = A.groups_core(nm, wa, H)
    assert int(g["blk"].sum()) == int(prev[nm]["n_blk_haps"]), (nm, g["blk"].sum(), prev[nm]["n_blk_haps"])
    z = dict(np.load(A.A + "epo/%s.npz" % nm)); anc = A.anc_consensus(z)
    ci = np.where(core)[0]
    pos = w["pos"][ci]; p19 = w["pos19"][ci]
    ref = np.array([CODE.get(str(x), 0) for x in w["ref"][ci]]); alt = np.array([CODE.get(str(x), 0) for x in w["alt"][ci]])
    Hc = H[core]; pb = Hc[:, g["blk"]].mean(1); po = Hc[:, g["ord"]].mean(1)
    anc_site = np.array([anc[p - b] if 0 <= p - b < L else 0 for p in pos])
    diag0 = ((pb >= 0.65) & (po <= 0.15)) | ((pb <= 0.35) & (po >= 0.85))
    diag = diag0 & (anc_site > 0) & (p19 > 0)
    blk_al = np.where(pb >= 0.5, alt, ref); ord_al = np.where(pb >= 0.5, ref, alt)
    # African haplotype indices in Hall: afr_h mask; blk/ord are indices within African haplotypes
    afr_idx = np.where(A.afr_h)[0]
    blk_full = np.zeros(Hall.shape[1], bool); blk_full[afr_idx[g["blk"]]] = True
    ord_full = np.zeros(Hall.shape[1], bool); ord_full[afr_idx[g["ord"]]] = True
    # Denisovan
    den, denq = arch_at(w["den_pos19"], w["den_gt"], w["den_gq_all"], p19)
    nea = dict(np.load(SC + "nea_%s.npz" % nm))
    vin, vinq = arch_at(nea["vin_pos19"], nea["vin_gt"], nea["vin_gq"], p19)
    altn, altq = arch_at(nea["altnea_pos19"], nea["altnea_gt"], nea["altnea_gq"], p19)
    ch = dict(np.load(SC + "chag_%s.npz" % nm)); ba = dict(np.load(SC + "ballito_%s.npz" % nm))
    def bam_at(d):
        m = {int(p): i for i, p in enumerate(d["pos19"])}
        cnt = np.zeros((len(p19), 4), np.int16); dr = np.full(len(p19), -1, np.int8)
        for j, p in enumerate(p19):
            i = m.get(int(p))
            if i is not None: cnt[j] = d["cnt"][i]; dr[j] = d["draw"][i]
        return cnt, dr
    chcnt, chdr = bam_at(ch); bacnt, badr = bam_at(ba)
    np.savez_compressed(out, pos=pos, pos19=p19, ref=ref, alt=alt, pb=pb, po=po, anc=anc_site, diag=diag, diag0=diag0, blk_al=blk_al, ord_al=ord_al,
        Hall=np.packbits(Hall[ci].astype(np.uint8), axis=1), blk_full=blk_full, ord_full=ord_full, afr_h=A.afr_h,
        den=den, denq=denq, vin=vin, vinq=vinq, altnea=altn, altneaq=altq, chag_cnt=chcnt, chag_draw=chdr, ballito_cnt=bacnt, ballito_draw=badr,
        b38=b, e38=e, ch=str(w["ch"]))
    print(nm[16:], "diag", int(diag.sum()), "prev s1_diag", prev[nm]["s1_diag"], "den called", int((den[:, 0] > 0).sum()), flush=True)
