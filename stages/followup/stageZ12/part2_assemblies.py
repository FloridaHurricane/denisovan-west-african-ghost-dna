#!/usr/bin/env python3
"""Stage Z12 Part 2: Complete-assembly check of chr10 Block D +-20 kb in HPRC Release 2 (v2.1).
UNTESTED HYPOTHESIS WORK. Open data only (HPRC Release 2 Minigraph-Cactus v2.1 pangenome VCFs,
GRCh38, AWS S3 s3://human-pangenomics; UCSC GRCh38 reference sequence).
All downloaded bytes logged to bytes_Z12.log.
"""
import os, sys, json, gzip, collections, urllib.request
import numpy as np

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY")
import elib as L

Z12 = "/workspace/ghost-dna/stageZ12/"
SC = Z12 + "scratch/"
RES = Z12 + "results/"
L.LOG = Z12 + "bytes_Z12.log"
L.LIMIT = 950e6

T0, T1 = 64664651, 64698911
W0, W1 = T0 - 20_000, T1 + 20_000  # 64,644,651 - 64,718,911 (74,260 bp)

BASE = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/"

def fetch_vcf_header(url, tag):
    """Fetch VCF header lines from start of BGZF-compressed VCF."""
    hdr_bytes = b""
    off = 0
    while True:
        buf = L.http(url, off, off + 262143, tag=tag + "_hdr")
        cons = 0
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs
            hdr_bytes += dd
            if b"\n#CHROM\t" in hdr_bytes or hdr_bytes.startswith(b"#CHROM\t"):
                break
        if b"\n#CHROM\t" in hdr_bytes or hdr_bytes.startswith(b"#CHROM\t") or cons == 0:
            break
        off += cons
        if off > 2_000_000:
            raise RuntimeError("Header > 2 MB")
    lines = hdr_bytes.decode("utf-8", errors="replace").split("\n")
    chrom_line = [l for l in lines if l.startswith("#CHROM\t")][0]
    samples = chrom_line.split("\t")[9:]
    return samples

def fetch_vcf_region(url, tbi_path, chrom, beg, end, tag):
    """Exact-range tabix fetch of VCF lines overlapping [beg, end]."""
    refs = L.parse_tbi(open(tbi_path, "rb").read())
    # Fetch slightly earlier (beg - 50000) to catch any large SV starting before beg that overlaps beg
    v0, lin = L.start_voff(refs, chrom, max(1, beg - 50_000), end)
    if v0 is None:
        return []
    ei = min((end >> 14) + 1, len(lin) - 1)
    a = v0 >> 16
    est = None
    for x in lin[ei:]:
        if (x >> 16) > a:
            est = x >> 16
            break
    if est is None:
        est = a + 600_000
    texts = []
    first = True
    nxt = a
    target = est + 70_000
    for loop in range(30):
        buf = L.http(url, nxt, target, tag=tag)
        cons = 0
        eof = False
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs
            if len(dd) == 0:
                eof = True
                break
            if first:
                dd = dd[v0 & 0xffff:]
                first = False
            texts.append(dd)
        if eof or len(buf) < target - nxt + 1 or cons == 0:
            break
        if L.last_pos(b"".join(texts[-3:])) > end:
            break
        nxt = nxt + cons
        target = nxt + 262144
    out = []
    for raw_line in b"".join(texts).split(b"\n"):
        if not raw_line or raw_line.startswith(b"#"):
            continue
        f = raw_line.decode("utf-8", errors="replace").split("\t")
        if len(f) < 10:
            continue
        if f[0] != chrom:
            continue
        p = int(f[1])
        ref_len = len(f[3])
        if p + ref_len - 1 < beg:
            continue
        if p > end:
            break
        out.append(f)
    return out

# 1. Build diagnostic Denisovan-shared alleles of Block D from Stage Y chr10_D.npz
y_npz = np.load("/workspace/ghost-dna/followup/stageY/haplotype_slices/chr10_D.npz")
hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)
y_pos = y_npz["pos"]
y_ref = y_npz["ref"].astype(str)
y_alt = y_npz["alt"].astype(str)
y_den = y_npz["den"]
y_vin = y_npz["vin"]
y_nhap = int(y_npz["nhap"])
y_H = np.unpackbits(y_npz["H"], axis=1)[:, :y_nhap]

score = hs["score"].astype(float)
region = hs["region"].astype(str)
dataset = hs["dataset"].astype(str)
ok = np.isin(dataset, ["1KG", "HGDP"])
is_afr = ok & (((dataset == "1KG") & (region == "1KG_AFR")) | ((dataset == "HGDP") & (region == "AFRICA")))
afrD = np.where(is_afr & (score >= 0.8))[0]
afrN = np.where(is_afr & (score < 0.2))[0]

diag_sites = {}  # pos -> (ref, alt, d_allele_char)
for i in range(len(y_pos)):
    p = int(y_pos[i])
    if p < T0 or p > T1:
        continue
    af_D = float(y_H[i, afrD].mean())
    af_N = float(y_H[i, afrN].mean())
    # Diagnostic Denisovan-shared: D carries allele at >=0.90, non-D at <=0.10, Denisovan carries it, Vindija lacks it
    if af_D >= 0.90 and af_N <= 0.10 and y_den[i] >= 1 and y_vin[i] == 0:
        diag_sites[p] = (y_ref[i], y_alt[i], y_alt[i])
    elif af_D <= 0.10 and af_N >= 0.90 and y_den[i] == 0 and y_vin[i] == 2:
        diag_sites[p] = (y_ref[i], y_alt[i], y_ref[i])

print(f"Diagnostic Denisovan-shared Block D SNPs (af_D>=0.9, af_nonD<=0.1, Den+, Vin-): {len(diag_sites)}")

# Load 1000G/HGDP sample->population map from Stage Y
sample_pop = {}
with open("/workspace/ghost-dna/followup/stageY/haplotype_slices/ped.txt") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 7:
            # check format
            pass
# Read ped.txt and hgdp_meta.txt cleanly
with open("/workspace/ghost-dna/followup/stageY/haplotype_slices/ped.txt") as f:
    hdr_p = f.readline().strip().split("\t")
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 2:
            # Usually FamilyID, IndividualID, ..., Population, Superpopulation
            d = dict(zip(hdr_p, parts))
            sid = d.get("Individual ID") or d.get("Sample") or parts[1]
            pop_v = d.get("Population") or (parts[6] if len(parts) > 6 else "")
            sup_v = d.get("Superpopulation") or (parts[7] if len(parts) > 7 else "")
            sample_pop[sid] = (pop_v, sup_v)

with open("/workspace/ghost-dna/followup/stageY/haplotype_slices/hgdp_meta.txt") as f:
    hdr_h = f.readline().strip().split("\t")
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) >= 4:
            d = dict(zip(hdr_h, parts))
            sid = d.get("sample") or parts[0]
            pop_v = d.get("population") or parts[1]
            reg_v = d.get("region") or parts[2]
            if sid not in sample_pop:
                sample_pop[sid] = (pop_v, reg_v)

# Also fetch HPRC Release 2 sample metadata if available (tiny CSV on GitHub)
for meta_url in [
    "https://raw.githubusercontent.com/human-pangenomics/hprc_intermediate_assembly/main/data_tables/sample/hprc_release2_sample_metadata.csv",
    "https://raw.githubusercontent.com/human-pangenomics/HPP_Year1_Assemblies/main/assembly_index/Year1_assemblies_v2_genbank.index",
]:
    try:
        raw = L.http(meta_url, tag="hprc_meta")
        lines = raw.decode("utf-8", errors="replace").splitlines()
        if lines and len(lines) > 20:
            print(f"Fetched HPRC metadata from {meta_url} ({len(lines)} lines)")
            # Try CSV parsing
            import csv
            rd = csv.DictReader(lines)
            for row in rd:
                sid = row.get("sample_id") or row.get("sample") or row.get("Sample") or ""
                p = row.get("population_abbreviation") or row.get("population") or row.get("Population") or ""
                sp = row.get("superpopulation_abbreviation") or row.get("superpopulation") or row.get("Superpopulation") or ""
                if sid and (p or sp):
                    sample_pop[sid] = (p, sp)
            break
    except Exception:
        pass

# 2. Fetch HPRC v2.1 wave.vcf.gz (for SNP scoring), vcf.gz (unwaved bubbles), and raw.vcf.gz (raw graph bubbles)
wave_url = BASE + "hprc-v2.1-mc-grch38.wave.vcf.gz"
bub_url  = BASE + "hprc-v2.1-mc-grch38.vcf.gz"
raw_url  = BASE + "hprc-v2.1-mc-grch38.raw.vcf.gz"

samples_hprc = fetch_vcf_header(wave_url, "hprc_wave")
print(f"\nHPRC v2.1 GRCh38 samples: {len(samples_hprc)} (includes CHM13={('CHM13' in samples_hprc)})")

wave_recs = fetch_vcf_region(wave_url, SC + "hprc_wave.tbi", "chr10", W0, W1, "hprc_wave_reg")
bub_recs  = fetch_vcf_region(bub_url,  SC + "hprc_bub.tbi",  "chr10", W0, W1, "hprc_bub_reg")
raw_recs  = fetch_vcf_region(raw_url,  SC + "hprc_raw.tbi",  "chr10", W0, W1, "hprc_raw_reg")
print(f"Fetched records in chr10:{W0}-{W1}: wave={len(wave_recs)}, bub={len(bub_recs)}, raw={len(raw_recs)}")
print(f"Total bytes downloaded so far: {L.used()/1e6:.2f} MB")

# Build list of assembly haplotypes (some samples like CHM13 are haploid, diploid samples have 2 phased haps)
# Determine ploidy from first few records
sample_ploidy = {}
for s_i, sname in enumerate(samples_hprc):
    pl = 1
    for rec in wave_recs[:50]:
        gt = rec[9 + s_i].split(":")[0]
        if "|" in gt or "/" in gt:
            pl = 2
            break
    sample_ploidy[sname] = pl

hap_names = []
hap_to_sample = []  # (sample_idx, hap_idx_in_sample)
for s_i, sname in enumerate(samples_hprc):
    pl = sample_ploidy[sname]
    if pl == 1:
        hap_names.append(f"{sname}#0")
        hap_to_sample.append((s_i, 0))
    else:
        hap_names.append(f"{sname}#1")
        hap_to_sample.append((s_i, 0))
        hap_names.append(f"{sname}#2")
        hap_to_sample.append((s_i, 1))

nhaps = len(hap_names)
print(f"Total phased assembly haplotypes in HPRC v2.1: {nhaps}")

# 3. Score every HPRC haplotype on the diagnostic Denisovan-shared Block D alleles
diag_match = np.zeros(nhaps, dtype=int)
diag_called = np.zeros(nhaps, dtype=int)
matched_diag_pos = set()

for rec in wave_recs:
    p = int(rec[1])
    if p not in diag_sites:
        continue
    ref_b = rec[3]
    alts = rec[4].split(",")
    all_als = [ref_b] + alts
    exp_ref, exp_alt, d_char = diag_sites[p]
    if ref_b != exp_ref:
        continue
    # Find index of d_char
    if d_char not in all_als:
        continue
    d_idx = all_als.index(d_char)
    matched_diag_pos.add(p)
    for h_i, (s_i, c_i) in enumerate(hap_to_sample):
        gt = rec[9 + s_i].split(":")[0]
        parts = gt.replace("/", "|").split("|")
        if c_i >= len(parts):
            continue
        val = parts[c_i]
        if val == ".":
            continue
        diag_called[h_i] += 1
        if int(val) == d_idx:
            diag_match[h_i] += 1

print(f"Diagnostic SNPs matched in HPRC wave VCF: {len(matched_diag_pos)}/{len(diag_sites)}")
diag_score = np.where(diag_called > 0, diag_match / np.maximum(diag_called, 1), 0.0)

d_haps = [i for i in range(nhaps) if diag_score[i] >= 0.8 and diag_called[i] >= 20]
inter_haps = [i for i in range(nhaps) if 0.2 < diag_score[i] < 0.8 and diag_called[i] >= 20]
non_d_haps = [i for i in range(nhaps) if diag_score[i] <= 0.2 and diag_called[i] >= 20]

print(f"\nHPRC v2.1 Block D classification: D={len(d_haps)}, intermediate={len(inter_haps)}, non-D={len(non_d_haps)}")
d_carrier_rows = []
for h_i in d_haps:
    sname = samples_hprc[hap_to_sample[h_i][0]]
    p_info = sample_pop.get(sname, ("Unknown", "Unknown"))
    row = {
        "hap": hap_names[h_i],
        "sample": sname,
        "pop": p_info[0],
        "superpop": p_info[1],
        "diag_match": int(diag_match[h_i]),
        "diag_called": int(diag_called[h_i]),
        "diag_score": round(float(diag_score[h_i]), 4),
    }
    d_carrier_rows.append(row)
    print(f"  D-carrier: {hap_names[h_i]:>14s}  pop={p_info[0]:>8s} ({p_info[1]:>6s})  diag={diag_match[h_i]}/{diag_called[h_i]} ({diag_score[h_i]:.3f})")

if inter_haps:
    print("  Intermediate haplotypes:")
    for h_i in inter_haps:
        sname = samples_hprc[hap_to_sample[h_i][0]]
        p_info = sample_pop.get(sname, ("Unknown", "Unknown"))
        print(f"    {hap_names[h_i]:>14s}  pop={p_info[0]:>8s} ({p_info[1]:>6s})  diag={diag_match[h_i]}/{diag_called[h_i]} ({diag_score[h_i]:.3f})")

# Count African non-D haplotypes in HPRC
afr_nonD_haps = [i for i in non_d_haps if sample_pop.get(samples_hprc[hap_to_sample[i][0]], ("",""))[1] in ("AFR", "AFRICA", "1KG_AFR")]
print(f"African HPRC haplotypes: {len([r for r in d_carrier_rows if r['superpop'] in ('AFR','AFRICA','1KG_AFR')])} D / {len(afr_nonD_haps)} non-D")

# 4. Structural Variant, Inversion (AT tag '<' orientation), Insertion, Mobile Element & Missingness Check
def parse_info(info_str):
    d = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
        else:
            d[item] = True
    return d

def revcomp(s):
    tr = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return s.translate(tr)[::-1]

def analyze_bubbles(recs, label):
    sv_list = []
    inv_nodes = []
    missing_d = np.zeros(len(d_haps), dtype=int)
    missing_n = np.zeros(len(non_d_haps), dtype=int)
    n_in_D = 0
    n_in_flank = 0
    for rec in recs:
        p = int(rec[1])
        ref_s = rec[3]
        alts = rec[4].split(",")
        all_als = [ref_s] + alts
        info = parse_info(rec[7])
        in_D = (p <= T1 and (p + len(ref_s) - 1) >= T0)
        if in_D: n_in_D += 1
        else: n_in_flank += 1

        # Extract genotypes for D and non-D
        d_gts = []
        n_gts = []
        for idx_in_list, h_i in enumerate(d_haps):
            s_i, c_i = hap_to_sample[h_i]
            parts = rec[9 + s_i].split(":")[0].replace("/", "|").split("|")
            v = parts[c_i] if c_i < len(parts) else "."
            if v == ".":
                missing_d[idx_in_list] += 1
                d_gts.append(-1)
            else:
                d_gts.append(int(v))
        for idx_in_list, h_i in enumerate(non_d_haps):
            s_i, c_i = hap_to_sample[h_i]
            parts = rec[9 + s_i].split(":")[0].replace("/", "|").split("|")
            v = parts[c_i] if c_i < len(parts) else "."
            if v == ".":
                missing_n[idx_in_list] += 1
                n_gts.append(-1)
            else:
                n_gts.append(int(v))

        # Check AT tag for reverse-strand ('<') traversals (inversions in pangenome graph!)
        at_str = info.get("AT", "")
        if "<" in at_str:
            at_list = at_str.split(",")
            rev_al_idxs = [ai for ai, a in enumerate(at_list) if "<" in a]
            d_rev = sum(1 for g in d_gts if g in rev_al_idxs)
            n_rev = sum(1 for g in n_gts if g in rev_al_idxs)
            if d_rev > 0 or n_rev > 0:
                inv_nodes.append({
                    "pos": p, "in_D": in_D, "ref_len": len(ref_s),
                    "max_alt_len": max(len(a) for a in alts),
                    "rev_alleles": rev_al_idxs, "d_count": d_rev, "nonD_count": n_rev,
                    "AT_sample": at_list[rev_al_idxs[0]][:80],
                })

        # Check SVs: any allele with |len(alt) - len(ref)| >= 50 or max_len >= 50
        max_diff = max(abs(len(a) - len(ref_s)) for a in alts)
        max_len = max(len(ref_s), max(len(a) for a in alts))
        if max_diff >= 50 or max_len >= 50:
            # Summarize each non-ref allele with diff>=50 or len>=50
            for ai, alt_s in enumerate(alts, start=1):
                diff = len(alt_s) - len(ref_s)
                if abs(diff) < 50 and max(len(ref_s), len(alt_s)) < 50:
                    continue
                d_cnt = sum(1 for g in d_gts if g == ai)
                n_cnt = sum(1 for g in n_gts if g == ai)
                if d_cnt == 0 and n_cnt == 0:
                    continue
                sv_type = "INS" if diff >= 50 else ("DEL" if diff <= -50 else "SUB/COMPLEX")
                # Check if SUB/COMPLEX is an inversion (high k-mer match to revcomp of ref)
                is_inv_like = False
                if sv_type == "SUB/COMPLEX" and len(ref_s) >= 50 and len(alt_s) >= 50:
                    rc = revcomp(ref_s)
                    k = 15
                    km_ref = set(ref_s[j:j+k] for j in range(len(ref_s)-k+1))
                    km_rc  = set(rc[j:j+k] for j in range(len(rc)-k+1))
                    km_alt = set(alt_s[j:j+k] for j in range(len(alt_s)-k+1))
                    fwd_ov = len(km_alt & km_ref) / max(len(km_alt), 1)
                    rc_ov  = len(km_alt & km_rc)  / max(len(km_alt), 1)
                    if rc_ov > 0.5 and rc_ov > fwd_ov + 0.2:
                        is_inv_like = True
                sv_list.append({
                    "pos": p, "in_D": in_D, "type": sv_type, "ref_len": len(ref_s), "alt_len": len(alt_s),
                    "len_diff": diff, "d_count": d_cnt, "d_n": len(d_haps), "d_freq": round(d_cnt / max(len(d_haps), 1), 4),
                    "nonD_count": n_cnt, "nonD_n": len(non_d_haps), "nonD_freq": round(n_cnt / max(len(non_d_haps), 1), 4),
                    "is_inv_like": is_inv_like,
                })
    print(f"\n=== {label} summary (in_D={n_in_D}, in_flank={n_in_flank} records) ===")
    print(f"  Reverse-orientation ('<') AT nodes: {len(inv_nodes)}")
    for x in inv_nodes[:10]:
        print("   ", x)
    print(f"  SVs (>=50 bp): {len(sv_list)}")
    for sv in sv_list:
        tag = "IN_D" if sv["in_D"] else "FLANK"
        print(f"    [{tag:5s}] pos={sv['pos']} {sv['type']:11s} ref={sv['ref_len']} alt={sv['alt_len']} diff={sv['len_diff']:+d} | D={sv['d_count']}/{sv['d_n']} ({sv['d_freq']:.2f})  nonD={sv['nonD_count']}/{sv['nonD_n']} ({sv['nonD_freq']:.2f}) inv={sv['is_inv_like']}")
    print(f"  Mean missing genotypes per hap: D={missing_d.mean():.2f} (max {missing_d.max() if len(missing_d) else 0}) vs nonD={missing_n.mean():.2f} (max {missing_n.max() if len(missing_n) else 0})")
    return {
        "n_records_in_D": n_in_D,
        "n_records_in_flank": n_in_flank,
        "reverse_at_nodes": inv_nodes,
        "svs_50bp": sv_list,
        "missing_d_mean": round(float(missing_d.mean()), 3) if len(missing_d) else 0,
        "missing_d_max": int(missing_d.max()) if len(missing_d) else 0,
        "missing_nonD_mean": round(float(missing_n.mean()), 3) if len(missing_n) else 0,
    }

bub_summary = analyze_bubbles(bub_recs, "HPRC v2.1 Unwaved Bubble VCF (vcf.gz)")
raw_summary = analyze_bubbles(raw_recs, "HPRC v2.1 Raw Graph Bubble VCF (raw.vcf.gz)")

# 5. Reconstruct exact assembled lengths of Block D and Block D +-20kb across all D and non-D haps,
#    plus 31-mer forward & reverse-complement colinearity dotplot of a D assembly vs GRCh38!
ref_url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr10;start={W0-1};end={W1}"
raw_ref = L.http(ref_url, tag="ucsc_hg38_seq")
ref_seq = json.loads(raw_ref.decode())["dna"].upper()
assert len(ref_seq) == W1 - W0 + 1, f"Ref seq len {len(ref_seq)} != {W1 - W0 + 1}"
print(f"\nFetched GRCh38 chr10:{W0}-{W1} reference sequence ({len(ref_seq)} bp)")

# Compute exact net length delta (in bp) inside Block D and inside +-20kb for every D hap and every non-D hap
len_delta_D = np.zeros(nhaps, dtype=int)
len_delta_W = np.zeros(nhaps, dtype=int)

# Use unwaved bubble VCF (non-overlapping top-level bubbles)
for rec in bub_recs:
    p = int(rec[1])
    ref_s = rec[3]
    alts = rec[4].split(",")
    all_lens = [len(ref_s)] + [len(a) for a in alts]
    in_D = (p >= T0 and p <= T1)
    in_W = (p >= W0 and p <= W1)
    if not in_W:
        continue
    for h_i, (s_i, c_i) in enumerate(hap_to_sample):
        parts = rec[9 + s_i].split(":")[0].replace("/", "|").split("|")
        v = parts[c_i] if c_i < len(parts) else "."
        if v == "." or v == "0":
            continue
        ai = int(v)
        if ai < len(all_lens):
            delta = all_lens[ai] - all_lens[0]
            len_delta_W[h_i] += delta
            if in_D:
                len_delta_D[h_i] += delta

d_len_D = (T1 - T0 + 1) + len_delta_D[d_haps]
n_len_D = (T1 - T0 + 1) + len_delta_D[non_d_haps]
d_len_W = (W1 - W0 + 1) + len_delta_W[d_haps]
n_len_W = (W1 - W0 + 1) + len_delta_W[non_d_haps]
print(f"Assembled Block D length (GRCh38={T1-T0+1} bp):")
print(f"  D haps (n={len(d_haps)}):     min={d_len_D.min()}, median={int(np.median(d_len_D))}, max={d_len_D.max()} bp (delta {len_delta_D[d_haps].min():+d} to {len_delta_D[d_haps].max():+d} bp)")
print(f"  non-D haps (n={len(non_d_haps)}): min={n_len_D.min()}, median={int(np.median(n_len_D))}, max={n_len_D.max()} bp (delta {len_delta_D[non_d_haps].min():+d} to {len_delta_D[non_d_haps].max():+d} bp)")
print(f"Assembled Block D +-20kb length (GRCh38={W1-W0+1} bp):")
print(f"  D haps:     min={d_len_W.min()}, median={int(np.median(d_len_W))}, max={d_len_W.max()} bp")
print(f"  non-D haps: min={n_len_W.min()}, median={int(np.median(n_len_W))}, max={n_len_W.max()} bp")

# Reconstruct exact sequence for the first D-carrying African assembly haplotype and run 31-mer dotplot vs GRCh38
def reconstruct_seq(h_i):
    s_i, c_i = hap_to_sample[h_i]
    edits = []
    for rec in bub_recs:
        p = int(rec[1])
        ref_s = rec[3]
        if p < W0 or p + len(ref_s) - 1 > W1:
            continue
        parts = rec[9 + s_i].split(":")[0].replace("/", "|").split("|")
        v = parts[c_i] if c_i < len(parts) else "."
        if v == "." or v == "0":
            continue
        alts = rec[4].split(",")
        ai = int(v)
        if 1 <= ai <= len(alts):
            edits.append((p - W0, p - W0 + len(ref_s), alts[ai - 1]))
    edits.sort()
    pieces = []
    cur = 0
    for st, en, alt_s in edits:
        if st < cur:
            continue
        pieces.append(ref_seq[cur:st])
        pieces.append(alt_s.upper())
        cur = en
    pieces.append(ref_seq[cur:])
    return "".join(pieces)

dotplot_data = {}
if d_haps:
    rep_h = d_haps[0]
    rep_seq = reconstruct_seq(rep_h)
    K = 31
    # Index unique 31-mers in GRCh38
    ref_km = {}
    dup_km = set()
    for i in range(0, len(ref_seq) - K + 1, 5):  # every 5 bp for speed
        km = ref_seq[i:i+K]
        if "N" in km: continue
        if km in ref_km:
            dup_km.add(km)
        else:
            ref_km[km] = i
    for km in dup_km:
        del ref_km[km]

    fwd_x, fwd_y = [], []
    rev_x, rev_y = [], []
    for j in range(0, len(rep_seq) - K + 1, 20):
        km = rep_seq[j:j+K]
        if km in ref_km:
            fwd_x.append(ref_km[km])
            fwd_y.append(j)
        rc = revcomp(km)
        if rc in ref_km:
            rev_x.append(ref_km[rc])
            rev_y.append(j)
    max_diag_dev = int(max(abs(x - y) for x, y in zip(fwd_x, fwd_y))) if fwd_x else -1
    print(f"\n31-mer colinearity check ({hap_names[rep_h]} vs GRCh38 over 74.3 kb):")
    print(f"  Forward exact 31-mer hits: {len(fwd_x)}, max |x-y| offset: {max_diag_dev} bp")
    print(f"  Reverse-complement 31-mer hits: {len(rev_x)}")
    dotplot_data = {
        "rep_hap": hap_names[rep_h],
        "rep_sample": samples_hprc[hap_to_sample[rep_h][0]],
        "rep_len": len(rep_seq),
        "ref_len": len(ref_seq),
        "n_fwd_hits": len(fwd_x),
        "n_rev_hits": len(rev_x),
        "max_diag_offset_bp": max_diag_dev,
        "fwd_x": fwd_x[::5],
        "fwd_y": fwd_y[::5],
        "rev_x": rev_x,
        "rev_y": rev_y,
    }

out = {
    "panel": "HPRC Release 2 Minigraph-Cactus v2.1 (GRCh38)",
    "region": {"blockD_start": T0, "blockD_end": T1, "window_start": W0, "window_end": W1},
    "n_samples": len(samples_hprc),
    "n_haplotypes": nhaps,
    "n_diag_snps_defined": len(diag_sites),
    "n_diag_snps_matched": len(matched_diag_pos),
    "n_D_haplotypes": len(d_haps),
    "n_intermediate_haplotypes": len(inter_haps),
    "n_nonD_haplotypes": len(non_d_haps),
    "d_carriers": d_carrier_rows,
    "assembled_lengths": {
        "grch38_blockD_bp": T1 - T0 + 1,
        "grch38_window_bp": W1 - W0 + 1,
        "D_blockD_min_med_max": [int(d_len_D.min()), int(np.median(d_len_D)), int(d_len_D.max())] if len(d_haps) else [],
        "nonD_blockD_min_med_max": [int(n_len_D.min()), int(np.median(n_len_D)), int(n_len_D.max())] if len(non_d_haps) else [],
        "D_window_min_med_max": [int(d_len_W.min()), int(np.median(d_len_W)), int(d_len_W.max())] if len(d_haps) else [],
        "nonD_window_min_med_max": [int(n_len_W.min()), int(np.median(n_len_W)), int(n_len_W.max())] if len(non_d_haps) else [],
        "D_blockD_deltas": [int(x) for x in len_delta_D[d_haps]],
        "nonD_blockD_deltas_quantiles": [int(x) for x in np.quantile(len_delta_D[non_d_haps], [0, 0.05, 0.5, 0.95, 1.0])],
    },
    "bubble_vcf_summary": bub_summary,
    "raw_vcf_summary": raw_summary,
    "dotplot": dotplot_data,
    "bytes_downloaded_total": int(L.used()),
}
json.dump(out, open(RES + "part2_assemblies.json", "w"), indent=2)
print(f"\nSaved {RES}part2_assemblies.json. Total bytes downloaded so far: {L.used()/1e6:.2f} MB")
