#!/usr/bin/env python3
"""Stage Z12 Part 2b: HGSVC3 (v1.0 GRCh38) complete-assembly check + HPRC bubble inspection + YRI NA19240#1 dotplot."""
import os, sys, json, gzip, collections
import numpy as np

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
sys.path.insert(0, "/workspace/ghost-dna/stageZ12")
import elib as L

Z12 = "/workspace/ghost-dna/stageZ12/"
SC = Z12 + "scratch/"
RES = Z12 + "results/"
L.LOG = Z12 + "bytes_Z12.log"
L.LIMIT = 950e6

T0, T1 = 64664651, 64698911
W0, W1 = T0 - 20_000, T1 + 20_000

# Import helpers from part2
from part2_assemblies import fetch_vcf_header, fetch_vcf_region, diag_sites, sample_pop, revcomp

# 1. Query HGSVC3 v1.0 GRCh38 (SV inversions, SV ins/del, and SNVs to count D carriers)
HGSVC_BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Variant_Calls/1.0/GRCh38/"
hgsvc_files = {
    "inv": "variants_GRCh38_sv_inv_sym_HGSVC2024v1.0.vcf.gz",
    "sv":  "variants_GRCh38_sv_insdel_alt_HGSVC2024v1.0.vcf.gz",
    "snv": "variants_GRCh38_snv_snv_alt_HGSVC2024v1.0.vcf.gz",
}

hgsvc_out = {}
for tag, fn in hgsvc_files.items():
    tbi_p = SC + f"hgsvc3_{tag}.tbi"
    if not os.path.exists(tbi_p):
        raw = L.http(HGSVC_BASE + fn + ".tbi", tag=f"hgsvc3_{tag}_tbi")
        open(tbi_p, "wb").write(gzip.decompress(raw))
    refs = L.parse_tbi(open(tbi_p, "rb").read())
    c10 = "chr10" if "chr10" in refs else "10"
    est_b = L.est_bytes(refs, c10, W0, W1)
    print(f"HGSVC3 {tag}: est {est_b/1e6:.3f} MB")
    samps = fetch_vcf_header(HGSVC_BASE + fn, f"hgsvc3_{tag}")
    recs = fetch_vcf_region(HGSVC_BASE + fn, tbi_p, c10, W0, W1, f"hgsvc3_{tag}_reg")
    print(f"  samples={len(samps)}, records in chr10:{W0}-{W1}={len(recs)}")
    hgsvc_out[tag] = {"samples": samps, "recs": recs}

# Score HGSVC3 haplotypes on the 49 diagnostic Denisovan-shared SNPs
samps_h3 = hgsvc_out["snv"]["samples"]
nh3 = 2 * len(samps_h3)
dm = np.zeros(nh3, dtype=int)
dc = np.zeros(nh3, dtype=int)
matched = 0
for rec in hgsvc_out["snv"]["recs"]:
    p = int(rec[1])
    if p not in diag_sites: continue
    exp_ref, exp_alt, d_char = diag_sites[p]
    all_als = [rec[3]] + rec[4].split(",")
    if rec[3] != exp_ref or d_char not in all_als: continue
    d_idx = all_als.index(d_char)
    matched += 1
    for si in range(len(samps_h3)):
        parts = rec[9 + si].split(":")[0].replace("/", "|").split("|")
        for ci in range(min(2, len(parts))):
            if parts[ci] != ".":
                dc[2*si + ci] += 1
                if int(parts[ci]) == d_idx:
                    dm[2*si + ci] += 1

sc3 = np.where(dc > 0, dm / np.maximum(dc, 1), 0.0)
d3 = [i for i in range(nh3) if sc3[i] >= 0.8 and dc[i] >= 20]
n3 = [i for i in range(nh3) if sc3[i] <= 0.2 and dc[i] >= 20]
print(f"\nHGSVC3 Block D: matched {matched}/{len(diag_sites)} diag SNPs; D={len(d3)}/{nh3} haps, non-D={len(n3)}")
POP_TO_SUP = {
    "YRI":"AFR","LWK":"AFR","GWD":"AFR","MSL":"AFR","ESN":"AFR","ASW":"AFR","ACB":"AFR",
    "PUR":"AMR","MXL":"AMR","CLM":"AMR","PEL":"AMR",
    "CEU":"EUR","TSI":"EUR","FIN":"EUR","GBR":"EUR","IBS":"EUR",
    "CHB":"EAS","JPT":"EAS","CHS":"EAS","CDX":"EAS","KHV":"EAS",
    "GIH":"SAS","PJL":"SAS","BEB":"SAS","STU":"SAS","ITU":"SAS",
}
h3_carriers = []
for hi in d3:
    sn = samps_h3[hi // 2]
    pv, sp = sample_pop.get(sn, ("Unknown", "Unknown"))
    if not sp or sp == "Unknown": sp = POP_TO_SUP.get(pv, "Unknown")
    h3_carriers.append({"hap": f"{sn}#{(hi%2)+1}", "sample": sn, "pop": pv, "superpop": sp, "diag_match": int(dm[hi]), "diag_called": int(dc[hi]), "diag_score": round(float(sc3[hi]), 4)})
    print(f"  HGSVC3 D-carrier: {sn}#{(hi%2)+1}  pop={pv} ({sp})  diag={dm[hi]}/{dc[hi]}")

# Check HGSVC3 inversions and SVs in chr10:W0-W1
print(f"\nHGSVC3 inversions in chr10:{W0}-{W1}: {len(hgsvc_out['inv']['recs'])}")
for rec in hgsvc_out["inv"]["recs"]:
    print("  INV:", rec[:8])

print(f"HGSVC3 SVs (ins/del) in chr10:{W0}-{W1}: {len(hgsvc_out['sv']['recs'])}")
h3_svs = []
sv_samps = hgsvc_out["sv"]["samples"]
sv_s_map = {s: i for i, s in enumerate(sv_samps)}
for rec in hgsvc_out["sv"]["recs"]:
    p = int(rec[1])
    in_D = (p <= T1 and p + len(rec[3]) - 1 >= T0)
    diff = len(rec[4].split(",")[0]) - len(rec[3])
    d_cnt = 0; n_cnt = 0
    for hi in d3:
        sn = samps_h3[hi // 2]; ci = hi % 2
        if sn in sv_s_map:
            parts = rec[9 + sv_s_map[sn]].split(":")[0].replace("/", "|").split("|")
            if ci < len(parts) and parts[ci] not in (".", "0"): d_cnt += 1
    for hi in n3:
        sn = samps_h3[hi // 2]; ci = hi % 2
        if sn in sv_s_map:
            parts = rec[9 + sv_s_map[sn]].split(":")[0].replace("/", "|").split("|")
            if ci < len(parts) and parts[ci] not in (".", "0"): n_cnt += 1
    h3_svs.append({"pos": p, "id": rec[2], "in_D": in_D, "ref_len": len(rec[3]), "alt_len": len(rec[4].split(",")[0]), "diff": diff, "d_count": d_cnt, "d_n": len(d3), "nonD_count": n_cnt, "nonD_n": len(n3)})
    print(f"  [{'IN_D ' if in_D else 'FLANK'}] pos={p} id={rec[2]} diff={diff:+d} | D={d_cnt}/{len(d3)} nonD={n_cnt}/{len(n3)}")

# 2. Update part2_assemblies.json with HGSVC3 results, fixed superpops, and NA19240#1 (YRI, 49/49) dotplot
p2 = json.load(open(RES + "part2_assemblies.json"))
for r in p2["d_carriers"]:
    if not r["superpop"]:
        r["superpop"] = POP_TO_SUP.get(r["pop"], "Unknown")
p2["hgsvc3"] = {
    "panel": "HGSVC3 v1.0 (GRCh38)",
    "n_samples": len(samps_h3),
    "n_haplotypes": nh3,
    "n_D_haplotypes": len(d3),
    "d_carriers": h3_carriers,
    "inversions_in_window": len(hgsvc_out["inv"]["recs"]),
    "svs_in_window": h3_svs,
}

# Re-run dotplot on NA19240#1 (YRI, 49/49 D) and inspect the two SUB/COMPLEX bubbles
from part2_assemblies import bub_recs, hap_names, hap_to_sample, reconstruct_seq, ref_seq
yri_idx = hap_names.index("NA19240#1")
yri_seq = reconstruct_seq(yri_idx)
K = 31
ref_km = {}; dup_km = set()
for i in range(0, len(ref_seq) - K + 1, 5):
    km = ref_seq[i:i+K]
    if "N" in km: continue
    if km in ref_km: dup_km.add(km)
    else: ref_km[km] = i
for km in dup_km: del ref_km[km]
fx, fy, rx, ry = [], [], [], []
for j in range(0, len(yri_seq) - K + 1, 20):
    km = yri_seq[j:j+K]
    if km in ref_km: fx.append(ref_km[km]); fy.append(j)
    rc = revcomp(km)
    if rc in ref_km: rx.append(ref_km[rc]); ry.append(j)
max_off = int(max(abs(x - y) for x, y in zip(fx, fy)))
print(f"\nNA19240#1 (YRI, 49/49 D) 31-mer dotplot vs GRCh38: fwd={len(fx)}, rev={len(rx)}, max_offset={max_off} bp")
p2["dotplot"] = {
    "rep_hap": "NA19240#1", "rep_sample": "NA19240", "rep_pop": "YRI (AFR)",
    "rep_len": len(yri_seq), "ref_len": len(ref_seq),
    "n_fwd_hits": len(fx), "n_rev_hits": len(rx), "max_diag_offset_bp": max_off,
    "fwd_x": fx[::4], "fwd_y": fy[::4], "rev_x": rx, "rev_y": ry,
}

# Inspect exact SNP diffs inside the two diff=0 bubbles (64660372 and 64682058)
bubble_notes = []
for rec in bub_recs:
    p = int(rec[1])
    if p in (64660372, 64682058):
        ref_s = rec[3]; alts = rec[4].split(",")
        s_i, c_i = hap_to_sample[yri_idx]
        gt_v = int(rec[9 + s_i].split(":")[0].replace("/", "|").split("|")[c_i])
        d_seq = ([ref_s] + alts)[gt_v]
        snps = sum(a != b for a, b in zip(ref_s, d_seq)) if len(ref_s) == len(d_seq) else -1
        note = f"pos={p}: ref_len={len(ref_s)}, D_len={len(d_seq)}, point_diffs_vs_ref={snps} (exists as bubble only because non-D has polymorphic {len(ref_s)-1}-bp deletion)"
        bubble_notes.append(note)
        print("  Bubble note:", note)
p2["bubble_notes"] = bubble_notes
p2["bytes_downloaded_total"] = int(L.used())

json.dump(p2, open(RES + "part2_assemblies.json", "w"), indent=2)
print(f"\nUpdated {RES}part2_assemblies.json. Total bytes downloaded: {L.used()/1e6:.2f} MB")
