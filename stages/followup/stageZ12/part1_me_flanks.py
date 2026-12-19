#!/usr/bin/env python3
"""Stage Z12 Part 1: Middle Eastern chr10 Block D carriers' flanking haplotypes (+-500 kb).
UNTESTED HYPOTHESIS WORK. Open data only (gnomAD HGDP+1KG v3.1.2 phased v2 BCF, GRCh38;
HapMap II GRCh38 genetic map). All downloaded bytes logged to bytes_Z12.log.
"""
import os, sys, json, gzip, zipfile, collections
import numpy as np
import pysam

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2")
import elib as L, bcfrange as BR

Z12 = "/workspace/ghost-dna/stageZ12/"
SC = Z12 + "scratch/"
RES = Z12 + "results/"
os.makedirs(SC, exist_ok=True)
os.makedirs(RES, exist_ok=True)

L.LOG = Z12 + "bytes_Z12.log"
L.LIMIT = 950e6

T0, T1 = 64664651, 64698911  # Block D in GRCh38 (34,260 bp)
FLANK = 500_000
B38, E38 = T0 - FLANK, T1 + FLANK  # 64,164,651 - 65,198,911

GN10 = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr10.filtered.SNV_INDEL.phased.shapeit5.bcf"

# 1. Fetch +-500 kb phased slice if not already cached
npz_path = SC + "chr10_D_500kb.npz"
samp_path = SC + "samples_500kb.json"

if not os.path.exists(npz_path):
    print(f"Fetching gnomAD HGDP+1KG chr10:{B38}-{E38} ...")
    hf = SC + "gn10_hdr.bin"
    if not os.path.exists(hf):
        open(hf, "wb").write(BR.header(GN10, "gnomad_hdr10"))
    h = open(hf, "rb").read()
    t = h[9:].split(b"\x00")[0].decode()
    names = [l[13:].split(",")[0].rstrip(">") for l in t.split("\n") if l.startswith("##contig=<ID=")]
    rid = names.index("chr10")

    cf = SC + "gn10.csi"
    if not os.path.exists(cf):
        open(cf, "wb").write(L.http(GN10 + ".csi", tag="gnomad_csi10"))
    d = open(cf, "rb").read()
    if d[:2] == b"\x1f\x8b":
        d = gzip.decompress(d)
    ix = BR.parse_csi(d)

    tmp_bcf = SC + "tmp_500kb.bcf"
    BR.fetch(GN10, ix, rid, B38, E38, h, tmp_bcf, "gnomad_chr10D_500kb")

    vf = pysam.VariantFile(tmp_bcf)
    samples = list(vf.header.samples)
    ns = len(samples)
    pos, ref, alt, H = [], [], [], []
    n_total = 0
    for rec in vf:
        n_total += 1
        if rec.pos < B38 or rec.pos > E38:
            continue
        if len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1:
            continue
        gts = [s["GT"] for s in rec.samples.values()]
        hh = np.array(gts, dtype=np.int16)
        if hh.shape != (ns, 2) or hh.min() < 0 or hh.max() > 1:
            continue
        ac = int(hh.sum())
        if ac < 2 or ac > (2 * ns - 2):
            continue
        pos.append(rec.pos)
        ref.append(rec.ref)
        alt.append(rec.alts[0])
        H.append(np.packbits(hh.reshape(-1).astype(np.uint8)))
    vf.close()
    os.remove(tmp_bcf)
    pos = np.array(pos, np.int64)
    H = np.array(H, np.uint8)
    np.savez_compressed(npz_path, pos=pos, ref=np.array(ref), alt=np.array(alt), H=H, nhap=2 * ns)
    json.dump(samples, open(samp_path, "w"))
    print(f"Saved {len(pos)} biallelic MAC>=2 SNVs (from {n_total} records) across {ns} samples. Total bytes: {L.used()/1e6:.2f} MB")
else:
    print("Using cached", npz_path)

# 2. Fetch HapMap II GRCh38 chr10 genetic map (Beagle)
map_zip = SC + "plink.GRCh38.map.zip"
if not os.path.exists(map_zip):
    raw = L.http("https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip", tag="beagle_grch38_map")
    open(map_zip, "wb").write(raw)
    print(f"Downloaded plink.GRCh38.map.zip ({len(raw)/1e6:.2f} MB)")

with zipfile.ZipFile(map_zip) as zf:
    c10_name = [n for n in zf.namelist() if "chr10." in n and n.endswith(".map")][0]
    mpos, mcm = [], []
    with zf.open(c10_name) as f:
        for line in f:
            p = line.decode().split()
            if len(p) >= 4:
                mcm.append(float(p[2]))
                mpos.append(int(p[3]))
    mpos = np.array(mpos, np.int64)
    mcm = np.array(mcm, np.float64)

def bp_to_cm(bp):
    return float(np.interp(bp, mpos, mcm))

cm_T0, cm_T1 = bp_to_cm(T0), bp_to_cm(T1)
print(f"Block D genetic coords (GRCh38 HapMap): {cm_T0:.4f} - {cm_T1:.4f} cM (span {cm_T1-cm_T0:.4f} cM, rate {(cm_T1-cm_T0)/((T1-T0)/1e6):.2f} cM/Mb)")
print(f"Left 500kb ({B38}-{T0}): {cm_T0 - bp_to_cm(B38):.4f} cM (mean {(cm_T0-bp_to_cm(B38))/0.5:.2f} cM/Mb)")
print(f"Right 500kb ({T1}-{E38}): {bp_to_cm(E38) - cm_T1:.4f} cM (mean {(bp_to_cm(E38)-cm_T1)/0.5:.2f} cM/Mb)")

# 3. Load phased matrix and Stage Y haplotype annotations
z = np.load(npz_path)
pos = z["pos"]
samples = json.load(open(samp_path))
ns = len(samples)
nhap = 2 * ns
Hall = np.unpackbits(z["H"], axis=1)[:, :nhap].astype(np.float32)

hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)
score = hs["score"].astype(float)
region = hs["region"].astype(str)
dataset = hs["dataset"].astype(str)
pop = hs["pop"].astype(str)
assert len(score) == nhap, f"Sample mismatch: {len(score)} vs {nhap}"

ok = np.isin(dataset, ["1KG", "HGDP"])
isD = (score >= 0.8) & ok
is_afr = ok & (((dataset == "1KG") & (region == "1KG_AFR")) | ((dataset == "HGDP") & (region == "AFRICA")))
is_mena = (dataset == "HGDP") & (region == "MIDDLE_EAST")
is_eurasian = ok & (~is_afr) & (~is_mena)

afr_idx = np.where(is_afr)[0]
eur_idx = np.where(is_eurasian)[0]
mena_idx = np.where(is_mena)[0]
menaD = np.where(is_mena & isD)[0]
afrD = np.where(is_afr & isD)[0]

print(f"\nPanel sizes: AFR={len(afr_idx)} haps, Non-AFR Eurasian={len(eur_idx)} haps, MENA={len(mena_idx)} haps")
print(f"D carriers: AFR_D={len(afrD)} haps, MENA_D={len(menaD)} haps")
print("MENA D carriers:")
carriers_info = []
for h in menaD:
    sid = samples[h // 2]
    info = {
        "hap_idx": int(h),
        "sample_id": sid,
        "hap_copy": int(h % 2),
        "pop": str(pop[h]),
        "score": round(float(score[h]), 4),
    }
    carriers_info.append(info)
    print(f"  hap={h} sample={sid} copy={h%2} pop={pop[h]} D_score={score[h]:.3f}")

ind_counts = collections.Counter(h // 2 for h in menaD)
print("Homozygous MENA D individuals:", [samples[k] for k, v in ind_counts.items() if v > 1])

def pairwise_hamming(sites_mask, idxA, idxB):
    XA = Hall[sites_mask][:, idxA].T
    XB = Hall[sites_mask][:, idxB].T
    return XA @ (1.0 - XB).T + (1.0 - XA) @ XB.T

print("\n=== Pairwise similarity among the 11 MENA D haplotypes ===")
for label, lo, hi in [("Block D (34kb)", T0, T1), ("+-100kb flanks", T0-100_000, T1+100_000), ("+-250kb flanks", T0-250_000, T1+250_000)]:
    m = (pos >= lo) & (pos <= hi)
    Dmat = pairwise_hamming(m, menaD, menaD)
    span_kb = (hi - lo) / 1e3
    print(f"  {label} ({int(m.sum())} SNVs, {span_kb:.0f} kb):")
    near_pairs = []
    for i in range(len(menaD)):
        for j in range(i + 1, len(menaD)):
            rate = Dmat[i, j] / span_kb
            if rate < 0.10:
                near_pairs.append((i, j, float(Dmat[i, j]), round(float(rate), 4)))
    print(f"    Pairs with <0.10 diffs/kb: {len(near_pairs)}")
    for i, j, d, r in near_pairs[:15]:
        print(f"      {carriers_info[i]['sample_id']}({carriers_info[i]['pop'][:3]}) - {carriers_info[j]['sample_id']}({carriers_info[j]['pop'][:3]}): {d:.0f} diffs ({r:.4f}/kb)")

m100 = (pos >= T0 - 100_000) & (pos <= T1 + 100_000)
D100 = pairwise_hamming(m100, menaD, menaD) / ((T1 - T0 + 200_000) / 1e3)
parent = list(range(len(menaD)))
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
for i in range(len(menaD)):
    for j in range(i + 1, len(menaD)):
        if D100[i, j] < 0.05:
            pi, pj = find(i), find(j)
            if pi != pj:
                parent[pi] = pj
clusters = collections.defaultdict(list)
for i in range(len(menaD)):
    clusters[find(i)].append(i)
print(f"\nConnected components (<0.05 diffs/kb over +-100kb): {len(clusters)} distinct lineages:")
lineage_summary = []
for cid, members in enumerate(clusters.values()):
    pops = [carriers_info[i]["pop"] for i in members]
    sids = [carriers_info[i]["sample_id"] for i in members]
    lineage_summary.append({"cluster_id": cid, "n": len(members), "members": members, "pops": pops, "samples": sids})
    print(f"  Cluster {cid} (n={len(members)}): {list(zip(sids, pops))}")

for cl in lineage_summary:
    if cl["n"] >= 2:
        mem_haps = [menaD[i] for i in cl["members"]]
        left_ibd, right_ibd = 0, 0
        for step in range(1, 51):
            w_hi = T0 - (step - 1) * 10_000
            w_lo = T0 - step * 10_000
            m = (pos >= w_lo) & (pos < w_hi)
            if m.sum() < 5: continue
            Dm = pairwise_hamming(m, mem_haps, mem_haps)
            iu = np.triu_indices(len(mem_haps), 1)
            med = float(np.median(Dm[iu])) / 10.0
            if med < 0.10:
                left_ibd = step * 10
            else:
                break
        for step in range(1, 51):
            w_lo = T1 + (step - 1) * 10_000
            w_hi = T1 + step * 10_000
            m = (pos > w_lo) & (pos <= w_hi)
            if m.sum() < 5: continue
            Dm = pairwise_hamming(m, mem_haps, mem_haps)
            iu = np.triu_indices(len(mem_haps), 1)
            med = float(np.median(Dm[iu])) / 10.0
            if med < 0.10:
                right_ibd = step * 10
            else:
                break
        cl["internal_ibd_left_kb"] = left_ibd
        cl["internal_ibd_right_kb"] = right_ibd
        print(f"    Cluster {cl['cluster_id']} internal IBD span: left={left_ibd} kb, right={right_ibd} kb")

rng = np.random.default_rng(42)
mena_nonD_ctrl = rng.choice(np.where(is_mena & (~isD))[0], size=100, replace=False)
afr_nonD_ctrl = rng.choice(np.where(is_afr & (~isD))[0], size=100, replace=False)

win_defs = []
for k in range(20, 0, -1):
    win_defs.append((f"L{k}", T0 - k * 25_000, T0 - (k - 1) * 25_000, -(k - 0.5) * 25.0))
win_defs.append(("D", T0, T1, 0.0))
for k in range(1, 21):
    win_defs.append((f"R{k}", T1 + (k - 1) * 25_000, T1 + k * 25_000, (k - 0.5) * 25.0))

def eval_window(lo, hi, query_haps):
    m = (pos >= lo) & (pos < hi)
    nsites = int(m.sum())
    if nsites < 5:
        return None
    Da = pairwise_hamming(m, query_haps, afr_idx)
    De = pairwise_hamming(m, query_haps, eur_idx)
    afr_pos = {int(h): i for i, h in enumerate(afr_idx)}
    eur_pos = {int(h): i for i, h in enumerate(eur_idx)}
    for qi, h in enumerate(query_haps):
        for hh in (int(h), int(h ^ 1)):
            if hh in afr_pos: Da[qi, afr_pos[hh]] = 1e9
            if hh in eur_pos: De[qi, eur_pos[hh]] = 1e9

    nA = len(afr_idx)
    Dcomb = np.hstack([Da, De])
    nn10_afr = []
    dmin_afr = []
    dmin_eur = []
    span_kb = (hi - lo) / 1e3
    for qi in range(len(query_haps)):
        top10 = np.argpartition(Dcomb[qi], 10)[:10]
        nn10_afr.append(float((top10 < nA).mean()))
        dmin_afr.append(float(Da[qi].min()) / span_kb)
        dmin_eur.append(float(De[qi].min()) / span_kb)
    return {
        "n_sites": nsites,
        "nn10_afr": np.array(nn10_afr),
        "dmin_afr": np.array(dmin_afr),
        "dmin_eur": np.array(dmin_eur),
    }

win_results = []
for wname, lo, hi, mid_kb in win_defs:
    r_meD = eval_window(lo, hi, menaD)
    r_meC = eval_window(lo, hi, mena_nonD_ctrl)
    r_afD = eval_window(lo, hi, afrD)
    r_afC = eval_window(lo, hi, afr_nonD_ctrl)
    if r_meD is None:
        continue
    rec = {
        "name": wname,
        "lo": int(lo),
        "hi": int(hi),
        "mid_kb": float(mid_kb),
        "cm_lo": round(bp_to_cm(lo), 4),
        "cm_hi": round(bp_to_cm(hi), 4),
        "n_sites": r_meD["n_sites"],
        "menaD_nn10_afr_mean": round(float(r_meD["nn10_afr"].mean()), 4),
        "menaD_nn10_afr_per": [round(float(x), 2) for x in r_meD["nn10_afr"]],
        "menaD_dmin_afr_mean": round(float(r_meD["dmin_afr"].mean()), 4),
        "menaD_dmin_eur_mean": round(float(r_meD["dmin_eur"].mean()), 4),
        "menaD_frac_closer_afr": round(float((r_meD["dmin_afr"] < r_meD["dmin_eur"]).mean()), 4),
        "mena_nonD_nn10_afr_mean": round(float(r_meC["nn10_afr"].mean()), 4),
        "mena_nonD_frac_closer_afr": round(float((r_meC["dmin_afr"] < r_meC["dmin_eur"]).mean()), 4),
        "afrD_nn10_afr_mean": round(float(r_afD["nn10_afr"].mean()), 4),
        "afr_nonD_nn10_afr_mean": round(float(r_afC["nn10_afr"].mean()), 4),
    }
    win_results.append(rec)

print("\n=== 25-kb Windowed Ancestry Profile (selected windows) ===")
print(f"{'Win':>4s} {'Mid_kb':>7s} {'Sites':>5s} | {'ME_D NN10':>9s} {'ME_D<AFR':>8s} | {'ME_ctrl':>7s} {'AFR_D':>7s} {'AFR_ctrl':>8s}")
for r in win_results:
    if r["name"] in ("L20","L16","L12","L8","L6","L4","L3","L2","L1","D","R1","R2","R3","R4","R6","R8","R12","R16","R20"):
        print(f"{r['name']:>4s} {r['mid_kb']:7.1f} {r['n_sites']:5d} | {r['menaD_nn10_afr_mean']:9.3f} {r['menaD_frac_closer_afr']:8.2f} | {r['mena_nonD_nn10_afr_mean']:7.3f} {r['afrD_nn10_afr_mean']:7.3f} {r['afr_nonD_nn10_afr_mean']:8.3f}")

WIN_SZ = 25_000
STEP = 5_000
n_steps = (FLANK - WIN_SZ) // STEP + 1

left_nn10 = np.zeros((len(menaD), n_steps))
left_da = np.zeros((len(menaD), n_steps))
left_de = np.zeros((len(menaD), n_steps))
left_end_bp = np.zeros(n_steps, dtype=np.int64)

right_nn10 = np.zeros((len(menaD), n_steps))
right_da = np.zeros((len(menaD), n_steps))
right_de = np.zeros((len(menaD), n_steps))
right_end_bp = np.zeros(n_steps, dtype=np.int64)

for s in range(n_steps):
    lo_l = T0 - s * STEP - WIN_SZ
    hi_l = T0 - s * STEP
    left_end_bp[s] = lo_l + WIN_SZ // 2
    rl = eval_window(lo_l, hi_l, menaD)
    if rl is not None:
        left_nn10[:, s] = rl["nn10_afr"]
        left_da[:, s] = rl["dmin_afr"]
        left_de[:, s] = rl["dmin_eur"]
    else:
        left_nn10[:, s] = np.nan

    lo_r = T1 + s * STEP
    hi_r = T1 + s * STEP + WIN_SZ
    right_end_bp[s] = lo_r + WIN_SZ // 2
    rr = eval_window(lo_r, hi_r, menaD)
    if rr is not None:
        right_nn10[:, s] = rr["nn10_afr"]
        right_da[:, s] = rr["dmin_afr"]
        right_de[:, s] = rr["dmin_eur"]
    else:
        right_nn10[:, s] = np.nan

def find_run_length(nn10_row, da_row, de_row, edge_bp, direction, thresh=0.5, require_consec=3):
    """Walk outward from edge_bp; stop when require_consec consecutive windows fail African-like criterion."""
    consec_fail = 0
    last_pass_s = -1
    for s in range(len(nn10_row)):
        if np.isnan(nn10_row[s]):
            continue
        is_afr_win = (nn10_row[s] >= thresh) or (da_row[s] < de_row[s])
        if is_afr_win:
            consec_fail = 0
            last_pass_s = s
        else:
            consec_fail += 1
            if consec_fail >= require_consec:
                break
    if last_pass_s < 0:
        return 0.0, 0.0, False
    censored = (last_pass_s >= len(nn10_row) - 2)
    dist_bp = last_pass_s * STEP + WIN_SZ // 2
    if direction == "left":
        end_bp = edge_bp - dist_bp
        dist_cm = bp_to_cm(edge_bp) - bp_to_cm(end_bp)
    else:
        end_bp = edge_bp + dist_bp
        dist_cm = bp_to_cm(end_bp) - bp_to_cm(edge_bp)
    return dist_bp / 1e3, dist_cm, censored

print("\n=== Per-carrier African-like flanking run lengths (Def A: NN10>=0.5 or d_AFR<d_EUR, 3 consec fails) ===")
print(f"{'Sample':>10s} {'Pop':>11s} | {'Left_kb':>7s} {'Left_cM':>7s} {'C':>1s} | {'Right_kb':>8s} {'Right_cM':>8s} {'C':>1s} | {'Tot_kb':>7s} {'Tot_cM':>7s} | {'Strict_tot_cM':>13s}")

per_carrier_runs = []
for i, info in enumerate(carriers_info):
    l_kb, l_cm, l_c = find_run_length(left_nn10[i], left_da[i], left_de[i], T0, "left", thresh=0.5, require_consec=3)
    r_kb, r_cm, r_c = find_run_length(right_nn10[i], right_da[i], right_de[i], T1, "right", thresh=0.5, require_consec=3)
    def find_strict(nn10_row, edge_bp, direction):
        cf, lp = 0, -1
        for s in range(len(nn10_row)):
            if np.isnan(nn10_row[s]): continue
            if nn10_row[s] >= 0.5:
                cf = 0; lp = s
            else:
                cf += 1
                if cf >= 3: break
        if lp < 0: return 0.0, 0.0, False
        cens = (lp >= len(nn10_row) - 2)
        dbp = lp * STEP + WIN_SZ // 2
        if direction == "left":
            return dbp / 1e3, bp_to_cm(edge_bp) - bp_to_cm(edge_bp - dbp), cens
        else:
            return dbp / 1e3, bp_to_cm(edge_bp + dbp) - bp_to_cm(edge_bp), cens
    sl_kb, sl_cm, sl_c = find_strict(left_nn10[i], T0, "left")
    sr_kb, sr_cm, sr_c = find_strict(right_nn10[i], T1, "right")

    rec = dict(info)
    rec.update({
        "left_kb": round(l_kb, 1), "left_cm": round(l_cm, 4), "left_censored": bool(l_c),
        "right_kb": round(r_kb, 1), "right_cm": round(r_cm, 4), "right_censored": bool(r_c),
        "total_flank_kb": round(l_kb + r_kb, 1), "total_flank_cm": round(l_cm + r_cm, 4),
        "strict_left_kb": round(sl_kb, 1), "strict_left_cm": round(sl_cm, 4),
        "strict_right_kb": round(sr_kb, 1), "strict_right_cm": round(sr_cm, 4),
        "strict_total_cm": round(sl_cm + sr_cm, 4),
        "strict_total_kb": round(sl_kb + sr_kb, 1),
    })
    per_carrier_runs.append(rec)
    print(f"{info['sample_id']:>10s} {info['pop']:>11s} | {l_kb:7.1f} {l_cm:7.4f} {'*' if l_c else ' '} | {r_kb:8.1f} {r_cm:8.4f} {'*' if r_c else ' '} | {l_kb+r_kb:7.1f} {l_cm+r_cm:7.4f} | {sl_cm+sr_cm:13.4f}")

tot_cm_all = np.array([r["total_flank_cm"] for r in per_carrier_runs])
tot_kb_all = np.array([r["total_flank_kb"] for r in per_carrier_runs])
strict_cm_all = np.array([r["strict_total_cm"] for r in per_carrier_runs])
strict_kb_all = np.array([r["strict_total_kb"] for r in per_carrier_runs])

lin_cm = []
lin_strict_cm = []
lin_kb = []
for cl in lineage_summary:
    lin_cm.append(float(np.mean([per_carrier_runs[i]["total_flank_cm"] for i in cl["members"]])))
    lin_strict_cm.append(float(np.mean([per_carrier_runs[i]["strict_total_cm"] for i in cl["members"]])))
    lin_kb.append(float(np.mean([per_carrier_runs[i]["total_flank_kb"] for i in cl["members"]])))

def age_from_cm(mean_cm, gen_yr=29.0):
    if mean_cm <= 0:
        return {"mean_cm": 0, "gens": None, "years": None}
    mean_M = mean_cm / 100.0
    gens = 2.0 / mean_M
    return {"mean_cm": round(float(mean_cm), 4), "gens": round(float(gens), 1), "years_29": round(float(gens * gen_yr), 0)}

age_summary = {
    "all_11_defA": age_from_cm(tot_cm_all.mean()),
    "all_11_defB_strict": age_from_cm(strict_cm_all.mean()),
    "per_lineage_defA": age_from_cm(np.mean(lin_cm)),
    "per_lineage_defB_strict": age_from_cm(np.mean(lin_strict_cm)),
    "n_censored_sides_defA": int(sum(r["left_censored"] + r["right_censored"] for r in per_carrier_runs)),
    "mean_total_kb_all11_defA": round(float(tot_kb_all.mean()), 1),
    "median_total_kb_all11_defA": round(float(np.median(tot_kb_all)), 1),
    "mean_total_kb_all11_strict": round(float(strict_kb_all.mean()), 1),
    "mean_total_kb_per_lineage_defA": round(float(np.mean(lin_kb)), 1),
}

print("\n=== Age Summary (rough tract-length clock, 29 yr/gen; upper bound where censored) ===")
for k, v in age_summary.items():
    print(f"  {k}: {v}")

m50 = ((pos >= T0 - 50_000) & (pos < T0 - 1000)) | ((pos > T1 + 1000) & (pos <= T1 + 50_000))
Da50 = pairwise_hamming(m50, menaD, afr_idx)
nearest_afr_pops = []
for i, info in enumerate(carriers_info):
    top5 = np.argsort(Da50[i])[:5]
    pops5 = [str(pop[afr_idx[j]]) for j in top5]
    d5 = [round(float(Da50[i, j]) / 98.0, 3) for j in top5]
    is_afrD_5 = [bool(isD[afr_idx[j]]) for j in top5]
    nearest_afr_pops.append({"sample": info["sample_id"], "pop": info["pop"], "top5_afr_pops": pops5, "top5_diffs_per_kb": d5, "top5_are_afrD": is_afrD_5})
    print(f"  {info['sample_id']} ({info['pop']:>11s}) nearest AFR (+-50kb): {list(zip(pops5, d5, is_afrD_5))[:3]}")

out = {
    "region_grch38": {"blockD_start": T0, "blockD_end": T1, "window_start": B38, "window_end": E38, "n_snvs_mac2": int(len(pos))},
    "genetic_map_grch38": {
        "blockD_cm_start": round(cm_T0, 4),
        "blockD_cm_end": round(cm_T1, 4),
        "blockD_cm_span": round(cm_T1 - cm_T0, 4),
        "left_500kb_cm": round(cm_T0 - bp_to_cm(B38), 4),
        "right_500kb_cm": round(bp_to_cm(E38) - cm_T1, 4),
    },
    "carriers": per_carrier_runs,
    "lineages": lineage_summary,
    "window_profile_25kb": win_results,
    "age_summary": age_summary,
    "nearest_afr_50kb": nearest_afr_pops,
    "bytes_downloaded_total": int(L.used()),
}
json.dump(out, open(RES + "part1_me_flanks.json", "w"), indent=2)
np.savez_compressed(
    RES + "part1_sliding.npz",
    left_nn10=left_nn10, left_da=left_da, left_de=left_de, left_end_bp=left_end_bp,
    right_nn10=right_nn10, right_da=right_da, right_de=right_de, right_end_bp=right_end_bp,
)
print(f"\nSaved {RES}part1_me_flanks.json. Total bytes downloaded so far: {L.used()/1e6:.2f} MB")
