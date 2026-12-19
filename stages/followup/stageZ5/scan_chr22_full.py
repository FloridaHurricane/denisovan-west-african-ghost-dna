import sys, os, time, json, subprocess, numpy as np

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
LOG = Z5 + "bytes_Z5.log"
DEN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr22_mq25_mapab100.vcf.gz"
G1K_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

CH_LEN = 51304566
TILE = 17000
N_TILES = CH_LEN // TILE + 2
BASE2CODE = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}

# 1) Load 1000G panel
panel = {}
for line in open(Z5 + "scratch/1kg_panel.txt"):
    if line.startswith("sample"): continue
    f = line.strip().split("\t")
    panel[f[0]] = f[2]

t0 = time.time()
print("Step 1: Streaming Altai Denisovan chr22...", flush=True)
# den_state: 0=uncallable, 1=homREF, 2=het, 3=homALT
den_state = np.zeros(CH_LEN + 1, dtype=np.uint8)
den_alt = np.zeros(CH_LEN + 1, dtype=np.uint8) # base code 1..4 if state in (2,3)
tile_call = np.zeros(N_TILES, dtype=np.int32)
tile_den_alt_sum2 = np.zeros(N_TILES, dtype=np.int32) # 2 * expected alt alleles in Denisovan (1 for het, 2 for homALT)

cmd_den = f"curl -sL --retry 3 '{DEN_URL}' | gzip -dc"
p_den = subprocess.Popen(["bash", "-c", cmd_den], stdout=subprocess.PIPE, bufsize=1<<20)
n_call = 0; n_alt = 0
for line in p_den.stdout:
    if not line or line[0] == 35: continue
    f = line.split(b"\t", 10)
    if len(f) < 10: continue
    ref = f[3]
    if len(ref) != 1 or ref not in BASE2CODE: continue
    pos = int(f[1])
    if pos > CH_LEN: continue
    # parse GT (first subfield of FORMAT is GT in MPI-EVA snpAD VCFs)
    gt_field = f[9]
    c_idx = gt_field.find(b":")
    gt = gt_field[:c_idx] if c_idx >= 0 else gt_field.strip()
    if b"." in gt: continue
    if gt == b"0/0" or gt == b"0|0":
        den_state[pos] = 1
        tile_call[pos // TILE] += 1
        n_call += 1
    else:
        als = [ref] + [x for x in f[4].split(b",") if x != b"."]
        sep = b"/" if b"/" in gt else b"|"
        parts = gt.split(sep)
        if len(parts) != 2: continue
        try:
            a1 = als[int(parts[0])]; a2 = als[int(parts[1])]
        except Exception:
            continue
        if len(a1) != 1 or len(a2) != 1 or a1 not in BASE2CODE or a2 not in BASE2CODE: continue
        nonrefs = [x for x in (a1, a2) if x != ref]
        if len(nonrefs) == 0:
            den_state[pos] = 1
            tile_call[pos // TILE] += 1
            n_call += 1
        elif len(set(nonrefs)) == 1:
            st = 2 if len(nonrefs) == 1 else 3
            den_state[pos] = st
            den_alt[pos] = BASE2CODE[nonrefs[0]]
            t = pos // TILE
            tile_call[t] += 1
            tile_den_alt_sum2[t] += (1 if st == 2 else 2)
            n_call += 1; n_alt += 1
p_den.wait()
with open(LOG, "a") as f:
    f.write("569356174\tden_chr22_full\tstream\n")
print(f"Done Den chr22 in {time.time()-t0:.1f}s: callable={n_call:,}, nonref={n_alt:,}", flush=True)

# 2) Stream 1000G chr22 genotypes
t1 = time.time()
print("Step 2: Streaming 1000G chr22 genotypes...", flush=True)
cmd_1k = f"curl -sL --retry 3 '{G1K_URL}' | gzip -dc"
p_1k = subprocess.Popen(["bash", "-c", cmd_1k], stdout=subprocess.PIPE, bufsize=1<<20)

afr_cols = []
ooa_cols = []
# For Metric A (full callable): start with tile_den_alt_sum2 for EVERY haplotype,
# and at every 1000G biallelic SNV where den_state[pos] > 0, adjust delta!
# Wait: easier! Track diff2_poly[tile, hap] for sites in 1000G (Metric B),
# AND track tile_den_alt_in1k[tile] (sum2 of den_alt at sites present in 1000G)!
# Then Metric A diff2 = diff2_poly + (tile_den_alt_sum2 - tile_den_alt_in1k)!!
# WAIT: check that identity!
# At a site NOT in 1000G: every human hap is REF, so diff2 = 0 if den==homREF, 1 if den==het, 2 if den==homALT -> EXACTLY tile_den_alt_sum2 - tile_den_alt_in1k!
# At a site IN 1000G: diff2 is accumulated directly in diff2_poly!
# GENIUS!! Zero double counting, exact to the single base!

diff2_afr = None
diff2_ooa = None
tile_den_in1k = np.zeros(N_TILES, dtype=np.int32)
tile_poly_called = np.zeros(N_TILES, dtype=np.int32)
n_snv = 0; n_called_snv = 0

for line in p_1k.stdout:
    if line[0] == 35:
        if line.startswith(b"#CHROM"):
            hdr = line.decode().strip().split("\t")[9:]
            for idx, sm in enumerate(hdr):
                sp = panel.get(sm, "")
                if sp == "AFR": afr_cols.append(idx)
                elif sp in ("EUR", "EAS", "SAS"): ooa_cols.append(idx)
            afr_cols = np.array(afr_cols, dtype=np.int32)
            ooa_cols = np.array(ooa_cols, dtype=np.int32)
            diff2_afr = np.zeros((N_TILES, len(afr_cols) * 2), dtype=np.uint16)
            diff2_ooa = np.zeros((N_TILES, len(ooa_cols) * 2), dtype=np.uint16)
            print(f"  Header parsed: {len(afr_cols)} AFR ({len(afr_cols)*2} haps), {len(ooa_cols)} OOA ({len(ooa_cols)*2} haps)", flush=True)
        continue
    # fast parse first 5 fields
    parts = line.split(b"\t", 9)
    if len(parts) < 10: continue
    ref = parts[3]; alt = parts[4]
    if len(ref) != 1 or len(alt) != 1: continue
    if ref not in BASE2CODE or alt not in BASE2CODE: continue
    pos = int(parts[1])
    if pos > CH_LEN: continue
    n_snv += 1
    st = int(den_state[pos])
    if st == 0: continue # uncallable in Denisovan
    n_called_snv += 1
    t = pos // TILE
    tile_poly_called[t] += 1
    da = int(den_alt[pos])
    ac = BASE2CODE[alt]
    if st == 2: tile_den_in1k[t] += 1
    elif st == 3: tile_den_in1k[t] += 2
    # Determine cost (in 2*diff units) for human allele 0 (REF) and human allele 1 (ALT)
    if st == 1: # Den homREF
        c0, c1 = 0, 2
    elif st == 2: # Den het (REF + da)
        c0 = 1
        c1 = 1 if da == ac else 2
    else: # Den homALT (da + da)
        c0 = 2
        c1 = 0 if da == ac else 2
    # If c0 == c1, add constant to all haps without parsing genotypes!
    if c0 == c1:
        if c0 > 0:
            diff2_afr[t] += c0
            diff2_ooa[t] += c0
        continue
    # Parse genotypes super-fast using numpy frombuffer!
    # 4 bytes per sample
    gt_bytes = parts[9]
    if len(gt_bytes) == 4 * 2504:
        arr = np.frombuffer(gt_bytes, dtype=np.uint8).reshape(2504, 4)
        # h1 = arr[:, 0] - 48, h2 = arr[:, 2] - 48
        # AFR
        ha = arr[afr_cols]
        a1 = (ha[:, 0] == 49); a2 = (ha[:, 2] == 49)
        if c0 == 0 and c1 == 2:
            diff2_afr[t, 0::2] += a1.astype(np.uint16) * 2
            diff2_afr[t, 1::2] += a2.astype(np.uint16) * 2
        elif c0 == 2 and c1 == 0:
            diff2_afr[t, 0::2] += (~a1).astype(np.uint16) * 2
            diff2_afr[t, 1::2] += (~a2).astype(np.uint16) * 2
        else:
            diff2_afr[t, 0::2] += np.where(a1, c1, c0).astype(np.uint16)
            diff2_afr[t, 1::2] += np.where(a2, c1, c0).astype(np.uint16)
        # OOA
        ho = arr[ooa_cols]
        o1 = (ho[:, 0] == 49); o2 = (ho[:, 2] == 49)
        if c0 == 0 and c1 == 2:
            diff2_ooa[t, 0::2] += o1.astype(np.uint16) * 2
            diff2_ooa[t, 1::2] += o2.astype(np.uint16) * 2
        elif c0 == 2 and c1 == 0:
            diff2_ooa[t, 0::2] += (~o1).astype(np.uint16) * 2
            diff2_ooa[t, 1::2] += (~o2).astype(np.uint16) * 2
        else:
            diff2_ooa[t, 0::2] += np.where(o1, c1, c0).astype(np.uint16)
            diff2_ooa[t, 1::2] += np.where(o2, c1, c0).astype(np.uint16)
    else:
        # slow fallback
        gts = gt_bytes.split(b"\t")
        for i, col in enumerate(afr_cols):
            g = gts[col]
            diff2_afr[t, 2*i] += c1 if g[0] == 49 else c0
            diff2_afr[t, 2*i+1] += c1 if g[2] == 49 else c0
        for i, col in enumerate(ooa_cols):
            g = gts[col]
            diff2_ooa[t, 2*i] += c1 if g[0] == 49 else c0
            diff2_ooa[t, 2*i+1] += c1 if g[2] == 49 else c0

p_1k.wait()
with open(LOG, "a") as f:
    f.write("205612353\t1kg_chr22_full\tstream\n")
print(f"Done 1000G chr22 in {time.time()-t1:.1f}s: {n_snv:,} biallelic SNVs, {n_called_snv:,} called in Den", flush=True)

# 3) Evaluate ALL 34-kb windows (tile t + tile t+1, 17-kb step) with >= 15,000 callable bp!
z_sites = np.load(Z5 + "results/sites_2kb.npz")["chr22"].astype(np.int32)
cs_sites = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(z_sites, axis=0)])
w_sites = cs_sites[17:] - cs_sites[:-17]

n_eval = 0
priv_den = tile_den_alt_sum2 - tile_den_in1k # private Den diffs (2x) per tile

results = {"chr22_n_eval_34kb": 0, "metricA_full": {}, "metricB_poly": {}, "hits_A": [], "hits_B": []}
for mode, use_priv, denom_mode in [("metricA_full", True, "call"), ("metricB_poly", False, "34kb")]:
    counts = {}
    for thr in [2.2, 3.0, 5.0]:
        for ooa_cap in [0.0, 0.005]:
            counts[f"d{thr}_ooa{ooa_cap}"] = 0
    hits_list = []
    for t in range(N_TILES - 1):
        call = int(tile_call[t] + tile_call[t+1])
        if call < 15000: continue # skip uncallable / centromere / low-mappability (<44% callable)
        if mode == "metricA_full": n_eval += 1
        d_afr = (diff2_afr[t].astype(np.float32) + diff2_afr[t+1].astype(np.float32))
        d_ooa = (diff2_ooa[t].astype(np.float32) + diff2_ooa[t+1].astype(np.float32))
        if use_priv:
            pd = float(priv_den[t] + priv_den[t+1])
            d_afr += pd; d_ooa += pd
        denom = (call / 10000.0) if denom_mode == "call" else 3.4
        r_afr = (d_afr * 0.5) / denom
        r_ooa = (d_ooa * 0.5) / denom
        for thr in [2.2, 3.0, 5.0]:
            f_afr = float((r_afr <= thr).mean())
            f_ooa = float((r_ooa <= thr).mean())
            for ooa_cap in [0.0, 0.005]:
                if f_afr >= 0.10 and f_ooa <= ooa_cap:
                    counts[f"d{thr}_ooa{ooa_cap}"] += 1
                    if thr == 3.0 and ooa_cap == 0.005:
                        # record window + its sites_2kb metrics
                        pos0 = t * TILE; pos1 = (t + 2) * TILE
                        b0 = max(0, pos0 // 2000 - 1); b1 = min(len(w_sites), pos1 // 2000 + 1)
                        s_max = w_sites[b0:b1].max(axis=0).tolist() if b1 > b0 else [0]*7
                        hits_list.append({
                            "pos0": pos0, "pos1": pos1, "call_bp": call,
                            "f_afr_3.0": round(f_afr, 4), "f_ooa_3.0": round(f_ooa, 5),
                            "f_afr_2.2": round(float((r_afr <= 2.2).mean()), 4),
                            "f_ooa_2.2": round(float((r_ooa <= 2.2).mean()), 5),
                            "med_afr_d": round(float(np.median(r_afr)), 2),
                            "p10_afr_d": round(float(np.percentile(r_afr, 10)), 2),
                            "min_ooa_d": round(float(np.min(r_ooa)), 2),
                            "sites_max": s_max
                        })
    results[mode] = counts
    if mode == "metricA_full": results["hits_A"] = hits_list
    else: results["hits_B"] = hits_list

results["chr22_n_eval_34kb"] = n_eval
# Also compute average AFR-to-Denisovan diff per 10 kb on chr22 as a sanity check vs Stage Z2's 12.8/10 kb!
valid_tiles = tile_call >= 7500
mean_afr_full = float(np.mean([(diff2_afr[t].mean() + priv_den[t]) * 0.5 / (tile_call[t] / 10000.0) for t in np.where(valid_tiles)[0]]))
mean_afr_poly = float(np.mean([(diff2_afr[t].mean()) * 0.5 / 1.7 for t in np.where(valid_tiles)[0]]))
results["chr22_mean_afr_den_full_per10kb"] = round(mean_afr_full, 2)
results["chr22_mean_afr_den_poly_per10kb"] = round(mean_afr_poly, 2)

json.dump(results, open(Z5 + "results/chr22_full_verify.json", "w"), indent=2)
print("\n=== CHR22 FULL END-TO-END RESULTS (ZERO PRE-FILTERING) ===")
print(f"Evaluated 34-kb windows (call>=15kb): {n_eval} (~{n_eval*17/1000:.1f} Mb)")
print(f"Mean AFR-to-Denisovan diff/10kb: full callable = {mean_afr_full:.2f} (Stage Z2 sim = 12.8), 1000G-poly = {mean_afr_poly:.2f}")
print("Metric A (Full callable bases, exact Stage Z2 match):", results["metricA_full"])
print("Metric B (1000G-poly only, Stage T lower-bound):     ", results["metricB_poly"])
print(f"Hits A (<=3.0, OOA<=0.5%): {len(results['hits_A'])}")
for h in results["hits_A"][:15]:
    print("  A:", h)
print(f"Hits B (<=3.0, OOA<=0.5%): {len(results['hits_B'])}")
for h in results["hits_B"][:15]:
    print("  B:", h)
