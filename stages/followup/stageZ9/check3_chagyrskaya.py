# Stage Z9 Check 3: Chagyrskaya 8 Neanderthal (Mafessoni et al. 2020, PNAS) at chr10 block D
import os, sys, json, numpy as np, pysam
os.environ["OMP_NUM_THREADS"] = "2"
os.environ.setdefault("CURL_CA_BUNDLE", "/etc/ssl/certs/ca-certificates.crt")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z9 = "/workspace/ghost-dna/followup/stageZ9/"
Z6 = "/workspace/ghost-dna/followup/stageZ6/"
Z4 = "/workspace/ghost-dna/followup/stageZ4/"
SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
LOG = Z9 + "bytes_Z9.log"
SC = Z9 + "scratch/"
os.makedirs(SC + "idx", exist_ok=True)
os.makedirs(Z9 + "results", exist_ok=True)

L = Yl.L; Yl.Y = Z9; Yl.SC = SC; L.LOG = LOG; L.LIMIT = 4_500_000_000
chain_dst = SC + "chain.gz"
if not os.path.exists(chain_dst):
    os.symlink("/workspace/ghost-dna/followup/stageX/scratch/chain.gz", chain_dst)

lo38, hi38 = 64664651, 64698911
s19, e19, _ = Yl.hg19_span("10", lo38, hi38)
L19 = e19 - s19 + 1
B2I = {"A": 0, "C": 1, "G": 2, "T": 3}
I2B = "ACGT"

counts_fn = Z9 + "results/chag_counts_chr10D.npz"
if os.path.exists(counts_fn):
    d = np.load(counts_fn)
    counts = d["counts"]; n_reads = int(d["n_reads"])
else:
    bam_url = "https://cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/chr10.rh.bam"
    bai_local = SC + "idx/chr10.rh.bam.bai"
    if not os.path.exists(bai_local):
        raw_bai = L.http(bam_url + ".bai", tag="chag_chr10_rh_bai")
        open(bai_local, "wb").write(raw_bai)
    bam = pysam.AlignmentFile(bam_url, "rb", index_filename=bai_local)
    contig = "10" if "10" in bam.references else "chr10"
    counts = np.zeros((L19, 4), dtype=np.int32)
    n_reads = 0
    for read in bam.fetch(contig, s19 - 1, e19):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_qcfail:
            continue
        if read.mapping_quality < 25: continue
        n_reads += 1
        seq = read.query_sequence; quals = read.query_qualities
        if seq is None or quals is None: continue
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            p1 = rpos + 1
            if s19 <= p1 <= e19 and quals[qpos] >= 20:
                bi = B2I.get(seq[qpos].upper())
                if bi is not None: counts[p1 - s19, bi] += 1
    bam.close()
    est_bam_bytes = n_reads * 65 + 100_000
    with open(LOG, "a") as lf:
        lf.write(f"{est_bam_bytes}\tchag_chr10D_bam_range\thtslib\n")
    np.savez_compressed(counts_fn, counts=counts, n_reads=n_reads, s19=s19, e19=e19)

dp = counts.sum(axis=1)
print(f"Chagyrskaya BAM reads={n_reads}, mean_depth={dp.mean():.2f}x, median_depth={np.median(dp):.1f}x, sites_dp>=10={(dp>=10).sum()}/{L19} ({100*(dp>=10).mean():.1f}%)", flush=True)

d_sites = json.load(open("/workspace/ghost-dna/followup/stageZ1/results/D_sites_hg19_hg38.json"))
TV_PAIRS = {("A","C"),("C","A"),("A","T"),("T","A"),("G","C"),("C","G"),("G","T"),("T","G")}
m_tot = m_cov = m_ord_hom = m_D_het = m_D_hom = m_unc = 0
tot_d_reads = tot_o_reads = tot_other_reads = 0
tv_d_reads = tv_o_reads = tv_other_reads = tv_sites = 0
d_carrying = []
for s in d_sites:
    p19 = int(s["hg19"])
    if p19 < s19 or p19 > e19: continue
    m_tot += 1
    c = counts[p19 - s19]
    d_al = s["Dallele"].upper(); o_al = s["other"].upper()
    cd = int(c[B2I[d_al]]); co = int(c[B2I[o_al]]); ctot = int(c.sum())
    coth = ctot - cd - co
    is_tv = (d_al, o_al) in TV_PAIRS
    tot_d_reads += cd; tot_o_reads += co; tot_other_reads += coth
    if is_tv:
        tv_sites += 1; tv_d_reads += cd; tv_o_reads += co; tv_other_reads += coth
    if ctot < 5: m_unc += 1; continue
    m_cov += 1
    fd = cd / ctot
    if fd >= 0.80: m_D_hom += 1; d_carrying.append({"pos19": p19, "d": cd, "o": co, "tot": ctot, "tv": is_tv})
    elif fd >= 0.20: m_D_het += 1; d_carrying.append({"pos19": p19, "d": cd, "o": co, "tot": ctot, "tv": is_tv})
    else: m_ord_hom += 1

print(f"83 D-markers: covered(dp>=5)={m_cov}/{m_tot}, ord_hom={m_ord_hom}, D_het={m_D_het}, D_hom={m_D_hom}", flush=True)
print(f"  All 83: D={tot_d_reads}, Ord={tot_o_reads}, other={tot_other_reads} ({100*tot_d_reads/(tot_d_reads+tot_o_reads+tot_other_reads):.2f}%)", flush=True)
print(f"  30 TV:  D={tv_d_reads}, Ord={tv_o_reads}, other={tv_other_reads} ({100*tv_d_reads/(tv_d_reads+tv_o_reads+tv_other_reads):.2f}%)", flush=True)

vin = np.load(Z6 + "results/vin_full_chr10D.npz")
alt = np.load(Z6 + "results/alt_full_chr10D.npz")
den = np.load(Z4 + "den_full/chr10_D.npz")
anc = np.load(Z4 + "ancestral/chr10_D.npz")
z = np.load(SL + "chr10_D.npz")
hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)

sc = hs["score"][Dt.hid]
H_hid = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])][:, Dt.hid]
mem_afr = np.where((sc >= 0.75) & Dt.AFRICANS)[0]
nonm_afr = np.where((sc < 0.25) & Dt.AFRICANS)[0]

MU_MAIN = 0.5e-9
FOSSIL = {"D": 0.0, "OrdA": 0.0, "Den": 65.0, "Vin": 52.0, "Alt": 122.0, "Chag": 80.0}
anc_b38 = int(anc["b38"])
poly_map = {}
for k, p in enumerate(z["pos"]):
    if lo38 <= p <= hi38:
        poly_map[int(p) - lo38] = (k, ord(str(z["ref"][k]).upper()), ord(str(z["alt"][k]).upper()))

def call_chag_gt(c, ref_ord):
    tot = int(c.sum())
    if tot < 10: return -1, 0
    order = np.argsort(c)[::-1]
    b1, c1 = int(order[0]), int(c[order[0]])
    b2, c2 = int(order[1]), int(c[order[1]])
    if (c1 + c2) / tot < 0.95: return -1, 0
    o1 = ord(I2B[b1]); o2 = ord(I2B[b2])
    if c2 >= 3 and (c2 / tot) >= 0.20:
        if o1 == ref_ord: return 1, o2
        elif o2 == ref_ord: return 1, o1
        else: return -1, 0
    else:
        if o1 == ref_ord: return 0, 0
        else: return 2, o1

def analyze(label, off_lo, off_hi):
    L_call = 0; rows = []
    ok_hc = (anc["h"][off_lo:off_hi+1] > 0) & (anc["c"][off_lo:off_hi+1] > 0)
    d_hc = float((anc["h"][off_lo:off_hi+1][ok_hc] != anc["c"][off_lo:off_hi+1][ok_hc]).mean())
    hc_fac = d_hc / 0.0123
    for off in range(off_lo, off_hi + 1):
        aidx = lo38 + off - anc_b38
        if aidx < 0 or aidx >= len(anc["anc"]): continue
        if anc["conf"][aidx] < 2: continue
        ab = int(anc["anc"][aidx]); hr = int(anc["h"][aidx])
        if ab == 0 or hr == 0: continue
        if off >= len(den["gt"]) or off >= len(vin["gt"]) or off >= len(alt["gt"]) or off >= L19: continue
        if den["gt"][off] < 0 or den["gq"][off] < 30: continue
        if vin["gt"][off] < 0 or vin["gq"][off] < 30: continue
        if alt["gt"][off] < 0 or alt["gq"][off] < 30: continue
        dr = int(den["ref"][off])
        if dr == 0 or dr != hr or int(vin["ref"][off]) != dr or int(alt["ref"][off]) != dr: continue
        cgt, calt = call_chag_gt(counts[off], dr)
        if cgt < 0: continue
        alt_set = set()
        has_g = off in poly_map
        if has_g:
            k, gr, ga = poly_map[off]
            if gr != dr: continue
            alt_set.add(ga)
        if den["gt"][off] > 0: alt_set.add(int(den["alt"][off]))
        if vin["gt"][off] > 0: alt_set.add(int(vin["alt"][off]))
        if alt["gt"][off] > 0: alt_set.add(int(alt["alt"][off]))
        if cgt > 0: alt_set.add(calt)
        if len(alt_set) > 1: continue
        L_call += 1
        if len(alt_set) == 0: continue
        alt_b = next(iter(alt_set))
        if ab != dr and ab != alt_b: L_call -= 1; continue
        flip = (ab == alt_b)
        if has_g:
            pD = float(H_hid[k, mem_afr].mean())
            pA = float(H_hid[k, nonm_afr].mean())
            if flip: pD, pA = 1.0 - pD, 1.0 - pA
        else:
            pD = pA = 1.0 if flip else 0.0
        gDen = float(den["gt"][off]) / 2.0
        gVin = float(vin["gt"][off]) / 2.0
        gAlt = float(alt["gt"][off]) / 2.0
        gChag = float(cgt) / 2.0
        if flip:
            gDen, gVin, gAlt, gChag = 1.0 - gDen, 1.0 - gVin, 1.0 - gAlt, 1.0 - gChag
        rows.append((pD, pA, gDen, gVin, gAlt, gChag))
    arr = np.array(rows, dtype=np.float64)
    pD, pA, gDen, gVin, gAlt, gChag = arr.T
    def dp(u, v): return float(np.sum(u * (1.0 - v) + (1.0 - u) * v))
    pairs = {
        "OrdA_Chag": dp(pA, gChag), "D_Chag": dp(pD, gChag),
        "Den_Chag": dp(gDen, gChag), "Vin_Chag": dp(gVin, gChag), "Alt_Chag": dp(gAlt, gChag),
        "OrdA_Vin": dp(pA, gVin), "OrdA_D": dp(pA, pD), "Den_Vin": dp(gDen, gVin),
    }
    ages_cal = {}; ages_uncal = {}
    for k, v in pairs.items():
        a1, a2 = k.split("_")
        d = v / L_call
        ages_uncal[k] = round((d / (2 * MU_MAIN) + 0.5 * (FOSSIL[a1] + FOSSIL[a2]) * 1e3) / 1e3, 1)
        ages_cal[k] = round((d / hc_fac / (2 * MU_MAIN) + 0.5 * (FOSSIL[a1] + FOSSIL[a2]) * 1e3) / 1e3, 1)
    der = {
        "D_Den_shared_not_Ord": int(((pD >= 0.80) & (gDen >= 0.5) & (pA < 0.05)).sum()),
        "D_Den_shared_present_in_Chag": int(((pD >= 0.80) & (gDen >= 0.5) & (pA < 0.05) & (gChag >= 0.5)).sum()),
        "D_priv_not_Ord_Den": int(((pD >= 0.80) & (pA < 0.05) & (gDen == 0.0)).sum()),
        "D_priv_present_in_Chag": int(((pD >= 0.80) & (pA < 0.05) & (gDen == 0.0) & (gChag >= 0.5)).sum()),
        "Ord_derived_not_D_Den": int(((pA >= 0.80) & (pD < 0.05) & (gDen == 0.0)).sum()),
        "Ord_derived_shared_with_Chag": int(((pA >= 0.80) & (pD < 0.05) & (gDen == 0.0) & (gChag >= 0.5)).sum()),
        "Ord_derived_shared_with_all3Nea": int(((pA >= 0.80) & (pD < 0.05) & (gDen == 0.0) & (gChag >= 0.5) & (gVin >= 0.5) & (gAlt >= 0.5)).sum()),
    }
    return {"label": label, "L_call": L_call, "hc_fac": round(hc_fac, 4),
            "diffs": {k: round(v, 2) for k, v in pairs.items()},
            "ages_cal_ka": ages_cal, "ages_uncal_ka": ages_uncal, "derived": der}

res = {
    "chag_bam": {"reads": n_reads, "mean_depth": round(float(dp.mean()), 2), "median_depth": float(np.median(dp)), "sites_dp10": int((dp >= 10).sum()), "span": L19},
    "d_markers_83": {"total": m_tot, "covered_dp5": m_cov, "ord_hom": m_ord_hom, "D_het": m_D_het, "D_hom": m_D_hom,
                     "all_reads_D": tot_d_reads, "all_reads_Ord": tot_o_reads, "all_reads_other": tot_other_reads,
                     "tv_sites": tv_sites, "tv_reads_D": tv_d_reads, "tv_reads_Ord": tv_o_reads, "tv_reads_other": tv_other_reads,
                     "d_carrying_sites": d_carrying},
    "full_34kb": analyze("Full 34.3 kb", 0, hi38 - lo38),
    "core_19kb": analyze("Clean 19.3-kb core", 15000, hi38 - lo38),
    "bytes_used": L.used(),
}
json.dump(res, open(Z9 + "results/check3_chagyrskaya.json", "w"), indent=2)
print("FULL 34.3 KB:", json.dumps(res["full_34kb"]), flush=True)
print("CORE 19.3 KB:", json.dumps(res["core_19kb"]), flush=True)
