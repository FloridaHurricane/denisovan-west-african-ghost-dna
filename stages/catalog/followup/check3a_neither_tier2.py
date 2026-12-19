#!/usr/bin/env python3
"""
Tier 2 Deep Verification of Genome-Wide Catalog:
Evaluates all 94 deep African-restricted archaic-closer stretches + top 6 Neither/Ghost
stretches + CTRL_MUC7 (101 loci total) with:
  1. UCSC hg19 Segmental Duplications (copy-trap filter)
  2. UCSC hg19 Recombination Rate (cM/Mb) + RefSeq gene annotation
  3. Altai Neanderthal confirmation (mq25_mapab100, EVA hg19)
  4. Ensembl EPO primate alignments (Chimp, Gorilla, Orangutan):
     - Local human-chimp divergence (d_HC) & mutation-rate calibration vs 360-window baseline
     - Calibrated molecular-clock split times (Ma)
     - Outgroup-polarized shared derived (new) mutations (Den-only, Nea-only, Both, AFR-only)
Everything here is an UNTESTED HYPOTHESIS using openly licensed public data.
"""
import os, sys, time, gzip, json, threading, urllib.request, urllib.error
import numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
import elib as L

CAT = "/workspace/ghost-dna/catalog/"
FU = "/workspace/ghost-dna/catalog/followup/"
SCR = FU + "scratch/"
IDX = SCR + "idx/"
RES = FU + "results/"

L.LOG = FU + "bytes_followup.log"
L.LIMIT = 1_900_000_000  # follow-up cap < 2 GB

G1K_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
DEN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
VIN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chr%s_mq25_mapab100.vcf.gz"
ALT_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz"

BASE2CODE = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}
ORD2CODE = {ord("A"): 1, ord("C"): 2, ord("G"): 3, ord("T"): 4}
MU_MAIN = 0.5e-9  # per bp per year (Stage Z6/Z8/Z9 convention)
FOSSIL = {"Den": 65.0, "Vin": 52.0, "Alt": 122.0}  # ka
LOCK = threading.Lock()
EPO_LOCK = threading.Semaphore(2)

t0 = time.time()

# Load 360-window genome-wide random baseline mean d_HC from Stage Z9
b360 = [json.loads(l) for l in open("/workspace/ghost-dna/followup/stageZ9/results/baseline_360.jsonl") if l.strip()]
b360_ok = [r for r in b360 if r.get("status") == "ok" and r.get("d_hc", 0) > 0]
MEAN_D_HC = float(np.mean([r["d_hc"] for r in b360_ok]))
print(f"Stage Z9 360-window baseline: n={len(b360_ok)}, mean d_HC={MEAN_D_HC:.5f}", flush=True)

# Load 1000G panel & header
panel = {}
PF = SCR + "1kg_panel.txt"
if not os.path.exists(PF):
    open(PF, "wb").write(L.http("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel", tag="panel"))
for line in open(PF):
    if line.startswith("sample"):
        continue
    f = line.strip().split("\t")
    if len(f) >= 3:
        panel[f[0]] = f[2]

hdr_buf = L.http(G1K_URL % "22", 0, 120000, tag="1kg_hdr_t2")
hdr_txt = b"".join(dd for _, _, dd in L.bgzf_iter2(hdr_buf)).decode("utf-8", "ignore")
afr_cols, ooa_cols = [], []
for line in hdr_txt.split("\n"):
    if line.startswith("#CHROM"):
        hdr = line.strip().split("\t")[9:]
        for idx, sm in enumerate(hdr):
            sp = panel.get(sm, "")
            if sp == "AFR":
                afr_cols.append(idx)
            elif sp in ("EUR", "EAS", "SAS"):
                ooa_cols.append(idx)
        break
afr_cols = np.array(afr_cols, dtype=np.int32)
ooa_cols = np.array(ooa_cols, dtype=np.int32)
n_afr_hap = len(afr_cols) * 2
n_ooa_hap = len(ooa_cols) * 2

# Load Tier 1 results and select Tier 2 loci
t1_rows = [json.loads(l) for l in open(RES + "tier1_eval.jsonl") if l.strip()]
t1_valid = [r for r in t1_rows if not r.get("skip")]
gw_valid = [r for r in t1_valid if r["source"] != "CTRL"]

neither_all = sorted(
    [r for r in gw_valid if r["f_blk_ooa"] <= 0.015 and r["d_blk_ord"] >= 28.0 and r["arch_type"] == "Neither/Ghost"],
    key=lambda r: -r["d_blk_ord"])
done_prev = {json.loads(l)["id"] for l in open(CAT + "results/tier2_verified.jsonl") if l.strip()}
tier2_plan = [r for r in neither_all if r["id"] not in done_prev]
print(f"Neither loci total {len(neither_all)}; already Tier-2 verified {len(neither_all)-len(tier2_plan)}; to verify {len(tier2_plan)}", flush=True)
import os
os.makedirs(SCR + "idx", exist_ok=True)

# Load .tbi indexes (1kg, den, vin already cached; download alt .tbi for needed chroms)
needed_chroms = sorted(set(r["ch"] for r in tier2_plan), key=int)
tbi = {"1kg": {}, "den": {}, "vin": {}, "alt": {}}
for ch in needed_chroms:
    for k, u in (("1kg", G1K_URL), ("den", DEN_URL), ("vin", VIN_URL)):
        fn = f"{IDX}{k}_chr{ch}.tbi"
        if not os.path.exists(fn):
            open(fn, "wb").write(gzip.decompress(L.http(u % ch + ".tbi", tag=f"tbi_{k}_{ch}")))
        tbi[k][ch] = L.parse_tbi(open(fn, "rb").read())
    afn = f"{IDX}alt_chr{ch}.tbi"
    if not os.path.exists(afn):
        raw = L.http(ALT_URL % ch + ".tbi", tag=f"tbi_alt_{ch}")
        open(afn, "wb").write(gzip.decompress(raw))
    tbi["alt"][ch] = L.parse_tbi(open(afn, "rb").read())
print(f"Loaded .tbi indexes for {len(needed_chroms)} chroms ({L.used()/1e6:.1f} MB total)", flush=True)

OUT_JSONL = RES + "check3_neither_tier2.jsonl"
done_ids = set()
if os.path.exists(OUT_JSONL):
    for line in open(OUT_JSONL):
        if line.strip():
            done_ids.add(json.loads(line)["id"])
todo = [r for r in tier2_plan if r["id"] not in done_ids]
print(f"Tier 2 todo: {len(todo)} ({len(done_ids)} already done)", flush=True)

def http_json(url, tag, timeout=45):
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "GhostDNA-catalog/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read()
            L.record(len(raw), tag)
            return json.loads(raw)
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(3 * (attempt + 1))
                continue
            if attempt < 2:
                time.sleep(2 * (attempt + 1))
                continue
            return None
        except Exception:
            if attempt < 2:
                time.sleep(2 * (attempt + 1))
                continue
            return None

def fetch_range_text(url, tbi_dict, ch, s, e, tag):
    lin = tbi_dict[ch][1]
    v0 = lin[min(s >> 14, len(lin) - 1)]
    ei = min((e >> 14) + 1, len(lin) - 1)
    a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 400000)
    target = est + 70000
    texts = []
    first = True
    nxt = a
    for _ in range(8):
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
        if L.last_pos(b"".join(texts[-2:])) >= e:
            break
        nxt += cons
        target = nxt + 300000
    return b"".join(texts)

def parse_archaic(raw, s, e):
    Llen = e - s + 1
    state = np.zeros(Llen, dtype=np.uint8)
    alt_code = np.zeros(Llen, dtype=np.uint8)
    ref_code = np.zeros(Llen, dtype=np.uint8)
    for line in raw.split(b"\n"):
        if not line or line[0] == 35:
            continue
        f = line.split(b"\t", 10)
        if len(f) < 10:
            continue
        pos = int(f[1])
        if pos < s:
            continue
        if pos > e:
            break
        ref = f[3]
        if len(ref) != 1 or ref not in BASE2CODE:
            continue
        gt_f = f[9]
        ci = gt_f.find(b":")
        gt = gt_f[:ci] if ci >= 0 else gt_f.strip()
        if b"." in gt:
            continue
        idx = pos - s
        ref_code[idx] = BASE2CODE[ref]
        if gt == b"0/0" or gt == b"0|0":
            state[idx] = 1
        else:
            als = [ref] + [x for x in f[4].split(b",") if x != b"."]
            sep = b"/" if b"/" in gt else b"|"
            parts = gt.split(sep)
            if len(parts) != 2:
                continue
            try:
                a1 = als[int(parts[0])]
                a2 = als[int(parts[1])]
            except Exception:
                continue
            if len(a1) != 1 or len(a2) != 1 or a1 not in BASE2CODE or a2 not in BASE2CODE:
                continue
            if a1 == ref and a2 == ref:
                state[idx] = 1
            elif a1 == ref or a2 == ref:
                state[idx] = 2
                alt_code[idx] = BASE2CODE[a2 if a1 == ref else a1]
            elif a1 == a2:
                state[idx] = 3
                alt_code[idx] = BASE2CODE[a1]
    return state, ref_code, alt_code

def fetch_epo_hg19(ch, s19, e19, lid):
    """Map hg19 -> hg38 via Ensembl REST and fetch EPO primate alignment on hg38, mapped back to hg19."""
    Llen = e19 - s19 + 1
    h_arr = np.zeros(Llen, dtype=np.uint8)
    c_arr = np.zeros(Llen, dtype=np.uint8)
    anc_arr = np.zeros(Llen, dtype=np.uint8)

    with EPO_LOCK:
        m = http_json(f"https://rest.ensembl.org/map/human/GRCh37/{ch}:{s19}..{e19}:1/GRCh38", f"map_{lid}")
        if not m or not m.get("mappings"):
            return h_arr, c_arr, anc_arr, None, None
        # Pick largest contiguous mapping on same chromosome
        best = max(
            [x for x in m["mappings"] if str(x["mapped"]["seq_region_name"]) == str(ch)],
            key=lambda x: x["mapped"]["end"] - x["mapped"]["start"],
            default=None
        )
        if not best:
            return h_arr, c_arr, anc_arr, None, None
        b38 = best["mapped"]["start"]
        e38 = best["mapped"]["end"]
        b19_m = best["original"]["start"]
        strand = best["mapped"].get("strand", 1)
        if strand != 1 or (e38 - b38) < 10000:
            return h_arr, c_arr, anc_arr, b38, e38
        offset = b38 - b19_m  # pos38 - offset = pos19

        cur = b38
        while cur <= e38:
            ce = min(e38, cur + 19999)
            url = (f"https://rest.ensembl.org/alignment/region/human/{ch}:{cur}-{ce}"
                   "?method=EPO;species_set_group=primates"
                   ";display_species_set=homo_sapiens"
                   ";display_species_set=pan_troglodytes"
                   ";display_species_set=gorilla_gorilla"
                   ";display_species_set=pongo_abelii")
            blks = http_json(url, f"epo_{lid}_{cur}")
            if isinstance(blks, list):
                for blk in blks:
                    alns = {a["species"]: a for a in blk.get("alignments", [])}
                    hs = alns.get("homo_sapiens")
                    if not hs or hs.get("strand", 1) != 1:
                        continue
                    hseq = hs["seq"].upper()
                    cseq = alns.get("pan_troglodytes", {}).get("seq", "").upper()
                    gseq = alns.get("gorilla_gorilla", {}).get("seq", "").upper()
                    oseq = alns.get("pongo_abelii", {}).get("seq", "").upper()
                    pos38 = hs["start"]
                    for i, hb in enumerate(hseq):
                        if hb == "-":
                            continue
                        pos19 = pos38 - offset
                        if s19 <= pos19 <= e19:
                            idx = pos19 - s19
                            hc = ORD2CODE.get(ord(hb), 0)
                            cc = ORD2CODE.get(ord(cseq[i]), 0) if i < len(cseq) else 0
                            gc = ORD2CODE.get(ord(gseq[i]), 0) if i < len(gseq) else 0
                            oc = ORD2CODE.get(ord(oseq[i]), 0) if i < len(oseq) else 0
                            if hc:
                                h_arr[idx] = hc
                            if cc:
                                c_arr[idx] = cc
                            # Consensus ancestral allele (require >=2 primates agreeing or chimp alone if others missing)
                            if cc and (cc == gc or cc == oc):
                                anc_arr[idx] = cc
                            elif gc and gc == oc:
                                anc_arr[idx] = gc
                            elif cc and gc == 0 and oc == 0:
                                anc_arr[idx] = cc
                        pos38 += 1
            cur = ce + 1
            time.sleep(0.12)
    return h_arr, c_arr, anc_arr, b38, e38

def verify_locus(item):
    lid = item["id"]
    ch = item["ch"]
    s = item["pos0"]
    e = item["pos1"]

    # 1) UCSC SegDup, Recombination Rate, RefSeq genes (hg19)
    sd = http_json(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=genomicSuperDups;chrom=chr{ch};start={s};end={e}", f"ucsc_sd_{lid}")
    segdup_items = sd.get("genomicSuperDups", []) if isinstance(sd, dict) else []
    segdup = len(segdup_items) > 0
    segdup_max_frac = round(max((float(x.get("fracMatch", 0)) for x in segdup_items), default=0.0), 4)

    rc = http_json(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=recombRate;chrom=chr{ch};start={max(0, s-500000)};end={e+500000}", f"ucsc_rc_{lid}")
    rc_items = rc.get("recombRate", []) if isinstance(rc, dict) else []
    rc_vals = [float(x.get("decodeAvg", x.get("marshfieldAvg", 0))) for x in rc_items if float(x.get("decodeAvg", 0)) > 0]
    recomb_cM_Mb = round(float(np.mean(rc_vals)), 3) if rc_vals else -1.0

    rg = http_json(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=refGene;chrom=chr{ch};start={max(0, s-25000)};end={e+25000}", f"ucsc_rg_{lid}")
    rg_items = rg.get("refGene", []) if isinstance(rg, dict) else []
    genes = sorted(set(x.get("name2", "") for x in rg_items if x.get("name2")))[:5]

    # 2) Ensembl EPO primate alignment (d_HC + ancestral allele)
    h_arr, c_arr, anc_arr, b38, e38 = fetch_epo_hg19(ch, s, e, lid)

    # 3) Stream Den, Vin, Alt, 1000G
    den_raw = fetch_range_text(DEN_URL % ch, tbi["den"][ch], ch, s, e, f"t2_den_{lid}")
    vin_raw = fetch_range_text(VIN_URL % ch, tbi["vin"][ch], ch, s, e, f"t2_vin_{lid}")
    alt_raw = fetch_range_text(ALT_URL % ch, tbi["alt"][ch], ch, s, e, f"t2_alt_{lid}")
    g1k_raw = fetch_range_text(G1K_URL % ch, tbi["1kg"][ch], ch, s, e, f"t2_1kg_{lid}")

    den_st, den_ref, den_alt = parse_archaic(den_raw, s, e)
    vin_st, _, vin_alt = parse_archaic(vin_raw, s, e)
    alt_st, _, alt_alt = parse_archaic(alt_raw, s, e)

    joint3 = (den_st > 0) & (vin_st > 0) & (alt_st > 0)
    call3 = int(joint3.sum())
    if call3 < 6000:
        joint3 = (den_st > 0) & (vin_st > 0)
        call3 = int(joint3.sum())

    # Local human-chimp divergence d_HC over jointly callable bases
    hc_mask = joint3 & (h_arr > 0) & (c_arr > 0)
    n_hc = int(hc_mask.sum())
    if n_hc >= 3000:
        d_hc = float((h_arr[hc_mask] != c_arr[hc_mask]).sum()) / n_hc
        hc_fac = d_hc / MEAN_D_HC
    else:
        d_hc = -1.0
        hc_fac = 1.0

    # Parse 1000G sites on joint3
    base_alt_ref = float(((alt_st == 3) & joint3).sum() + 0.5 * ((alt_st == 2) & joint3).sum())
    afr_rows = []
    pos_idx = []
    ref_codes = []
    alt_codes = []
    delta_alt = []
    afr_priv_dir = []

    for line in g1k_raw.split(b"\n"):
        if not line or line[0] == 35:
            continue
        f = line.split(b"\t")
        if len(f) < 10:
            continue
        pos = int(f[1])
        if pos < s:
            continue
        if pos > e:
            break
        idx = pos - s
        if not joint3[idx]:
            continue
        ref = f[3]
        alt = f[4]
        if len(ref) != 1 or len(alt) != 1 or ref not in BASE2CODE or alt not in BASE2CODE:
            continue
        rc_b = BASE2CODE[ref]
        ac_b = BASE2CODE[alt]

        gts = f[9:]
        afr_h = np.empty(n_afr_hap, dtype=np.uint8)
        for j, ci in enumerate(afr_cols):
            g = gts[ci]
            afr_h[2 * j] = 1 if g[0] == 49 else 0
            afr_h[2 * j + 1] = 1 if g[2] == 49 else 0
        af_afr = float(afr_h.mean())

        ooa_cnt = 0
        for ci in ooa_cols:
            g = gts[ci]
            if g[0] == 49:
                ooa_cnt += 1
            if g[2] == 49:
                ooa_cnt += 1
        af_ooa = ooa_cnt / n_ooa_hap
        if af_afr == 0.0 and af_ooa == 0.0:
            continue

        as_ = alt_st[idx]
        if as_ == 1:
            da = 1.0
        elif as_ == 2:
            da = 0.0 if alt_alt[idx] == ac_b else 0.5
        elif as_ == 3:
            da = -1.0 if alt_alt[idx] == ac_b else 0.0
        else:
            da = 0.0

        afr_rows.append(afr_h)
        pos_idx.append(idx)
        ref_codes.append(rc_b)
        alt_codes.append(ac_b)
        delta_alt.append(da)
        if af_afr >= 0.025 and af_ooa <= 0.01:
            afr_priv_dir.append(1)
        elif af_afr <= 0.975 and af_ooa >= 0.99:
            afr_priv_dir.append(-1)
        else:
            afr_priv_dir.append(0)

    A = np.vstack(afr_rows).astype(np.float32)
    priv_dir = np.array(afr_priv_dir, dtype=np.int8)
    priv_idx = np.where(priv_dir != 0)[0]
    P_afr = A[priv_idx].copy()
    flip = priv_dir[priv_idx] == -1
    P_afr[flip] = 1.0 - P_afr[flip]

    P_c = P_afr - P_afr.mean(axis=1, keepdims=True)
    u = np.ones(len(priv_idx), dtype=np.float32)
    for _ in range(12):
        v_vec = P_c.T @ u
        nv = np.linalg.norm(v_vec)
        if nv < 1e-8:
            break
        u = P_c @ v_vec
        nu = np.linalg.norm(u)
        if nu < 1e-8:
            break
        u /= nu
    if u.sum() < 0:
        u = -u
    core_mask = u > (0.25 * u.max())
    if core_mask.sum() < 10:
        core_mask = np.ones(len(priv_idx), dtype=bool)

    score_afr = P_afr[core_mask].mean(axis=0)
    p99 = float(np.percentile(score_afr, 99))
    thr = max(0.35, 0.50 * p99)
    blk_mask = score_afr >= thr
    ord_mask = score_afr <= 0.15

    scale = 10000.0 / call3
    da_arr = np.array(delta_alt, dtype=np.float32)
    dist_afr_alt = (base_alt_ref + da_arr @ A) * scale
    d_blk_alt = float(dist_afr_alt[blk_mask].mean()) if alt_st.sum() > 0 else -1.0
    d_ord_alt = float(dist_afr_alt[ord_mask].mean()) if alt_st.sum() > 0 else -1.0
    alt_adv = d_ord_alt - d_blk_alt

    # Outgroup-polarized shared derived (new) mutations on Blk branch (p_blk >= 0.65, p_ord <= 0.15)
    p_blk = A[:, blk_mask].mean(axis=1)
    p_ord = A[:, ord_mask].mean(axis=1)

    n_pol_blk = 0
    der_den_only = 0
    der_nea_only = 0
    der_both = 0
    der_afr_only = 0
    anc_ret_den = 0  # Blk carries ANCESTRAL allele while OrdA is derived, and Den also carries ancestral

    def arch_carries(st_arr, alt_arr, idx, rc_b, target_code):
        st = st_arr[idx]
        if st == 0:
            return None
        if st == 1:
            return target_code == rc_b
        if st == 3:
            return target_code == alt_arr[idx]
        # het: carries target if either ref or alt matches
        return (target_code == rc_b) or (target_code == alt_arr[idx])

    for k, idx in enumerate(pos_idx):
        anc = int(anc_arr[idx])
        if anc == 0:
            continue
        rc_b = ref_codes[k]
        ac_b = alt_codes[k]
        if anc != rc_b and anc != ac_b:
            continue
        # Determine which allele is enriched on Blk vs OrdA
        if p_blk[k] >= 0.65 and p_ord[k] <= 0.15:
            blk_code = ac_b
        elif p_blk[k] <= 0.35 and p_ord[k] >= 0.85:
            blk_code = rc_b
        else:
            continue

        is_derived = (blk_code != anc)
        c_den = arch_carries(den_st, den_alt, idx, rc_b, blk_code)
        c_vin = arch_carries(vin_st, vin_alt, idx, rc_b, blk_code)
        c_alt = arch_carries(alt_st, alt_alt, idx, rc_b, blk_code)
        c_nea = bool(c_vin or c_alt)

        if is_derived:
            n_pol_blk += 1
            if c_den and not c_nea:
                der_den_only += 1
            elif c_nea and not c_den:
                der_nea_only += 1
            elif c_den and c_nea:
                der_both += 1
            else:
                der_afr_only += 1
        else:
            if c_den:
                anc_ret_den += 1

    # Calibrated molecular-clock split times (Ma) using d_HC calibration
    # t (Ma) = (d_per_10kb * 1e-4 / (2 * MU_MAIN * hc_fac) + fossil_ka/2e3) / 1e6
    # Since 1e-4 / (2 * 0.5e-9) = 1e5 yr = 0.10 Ma per (diff/10kb)
    cal_div = hc_fac if hc_fac > 0.25 else 1.0
    t_blk_ord_cal = round((item["d_blk_ord"] * 0.10) / cal_div, 2)
    t_blk_den_cal = round((item["d_blk_den"] * 0.10) / cal_div + FOSSIL["Den"] / 2000.0, 2)
    t_blk_vin_cal = round((item["d_blk_vin"] * 0.10) / cal_div + FOSSIL["Vin"] / 2000.0, 2)
    t_blk_alt_cal = round((d_blk_alt * 0.10) / cal_div + FOSSIL["Alt"] / 2000.0, 2) if d_blk_alt > 0 else -1.0
    t_ord_den_cal = round((item["d_ord_den"] * 0.10) / cal_div + FOSSIL["Den"] / 2000.0, 2)

    # Final Tier 2 verified classification
    if segdup:
        verdict = "SegDup-artifact"
    elif t_blk_ord_cal < 1.8:
        verdict = "Shallow-after-dHC"
    else:
        # Check derived sharing + distance specificity
        if item["arch_type"] in ("Denisovan-specific", "Denisovan-leaning") and der_den_only >= 5 and der_den_only > der_nea_only * 2:
            verdict = "Verified-Denisovan-derived"
        elif item["arch_type"] in ("Neanderthal-specific", "Neanderthal-leaning") and der_nea_only >= 5 and der_nea_only > der_den_only * 2:
            verdict = "Verified-Neanderthal-derived"
        elif item["arch_type"] in ("Denisovan-specific", "Denisovan-leaning"):
            verdict = "Denisovan-closer-ancestral/mixed"
        elif item["arch_type"] in ("Neanderthal-specific", "Neanderthal-leaning"):
            verdict = "Neanderthal-closer-ancestral/mixed"
        elif item["arch_type"] == "Both-archaic":
            verdict = "Verified-Both-archaic"
        else:
            verdict = "Verified-Deep-Ghost"

    out = dict(item)
    out.update({
        "b38": b38,
        "e38": e38,
        "segdup": segdup,
        "segdup_max_frac": segdup_max_frac,
        "recomb_cM_Mb": recomb_cM_Mb,
        "genes": ",".join(genes) if genes else "intergenic",
        "n_hc": n_hc,
        "d_hc": round(d_hc, 5),
        "hc_fac": round(hc_fac, 3),
        "d_blk_alt": round(d_blk_alt, 2),
        "d_ord_alt": round(d_ord_alt, 2),
        "alt_adv": round(alt_adv, 2),
        "t_blk_ord_cal_Ma": t_blk_ord_cal,
        "t_blk_den_cal_Ma": t_blk_den_cal,
        "t_blk_vin_cal_Ma": t_blk_vin_cal,
        "t_blk_alt_cal_Ma": t_blk_alt_cal,
        "t_ord_den_cal_Ma": t_ord_den_cal,
        "n_pol_blk": n_pol_blk,
        "der_den_only": der_den_only,
        "der_nea_only": der_nea_only,
        "der_both": der_both,
        "der_afr_only": der_afr_only,
        "anc_ret_den": anc_ret_den,
        "verdict": verdict,
    })
    return out

completed = 0
errors = 0
with open(OUT_JSONL, "a") as out_f:
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(verify_locus, it): it for it in todo}
        for fut in as_completed(futs):
            it = futs[fut]
            try:
                res = fut.result()
                with LOCK:
                    out_f.write(json.dumps(res) + "\n")
                    out_f.flush()
                completed += 1
                if completed % 15 == 0 or completed == len(todo):
                    print(f"Tier 2 progress: {completed}/{len(todo)} ({errors} errs) | {L.used()/1e6:.1f} MB | {time.time()-t0:.0f}s", flush=True)
            except L.BudgetStop:
                print(f"BUDGET STOP at {L.used()/1e6:.1f} MB after {completed} loci!", flush=True)
                break
            except Exception as ex_err:
                errors += 1
                print(f"ERR {it['id']}: {ex_err}", flush=True)

print(f"Tier 2 finished in {time.time()-t0:.1f}s | {completed} verified | {errors} errs | Total bytes: {L.used()/1e6:.2f} MB", flush=True)
