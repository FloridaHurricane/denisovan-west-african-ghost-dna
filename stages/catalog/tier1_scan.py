#!/usr/bin/env python3
"""
Tier 1 Genome-Wide Catalog Scan (458 deduplicated autosome loci + 2 controls).
Streams 1000 Genomes Phase 3 (hg19), Altai Denisovan, and Vindija 33.19 Neanderthal
via tabix HTTP byte-range requests (max 4 workers, hard byte cap 1.50 GB).
Everything here is an UNTESTED HYPOTHESIS using openly licensed public data.
"""
import os, sys, time, gzip, json, threading
import numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
import elib as L

CAT = "/workspace/ghost-dna/catalog/"
SCR = CAT + "scratch/"
IDX = SCR + "idx/"
RES = CAT + "results/"
os.makedirs(IDX, exist_ok=True)
os.makedirs(RES, exist_ok=True)

L.LOG = CAT + "bytes_catalog.log"
L.LIMIT = 1_550_000_000  # 1.55 GB hard cap for Tier 1 (leaves room for Tier 2 <= 1.80 GB)

G1K_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
DEN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
VIN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chr%s_mq25_mapab100.vcf.gz"

CHROMS = [str(i) for i in range(1, 23)]
BASE2CODE = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}
LOCK = threading.Lock()

t0 = time.time()

# 1) Fetch 1000G panel
panel_fn = SCR + "1kg_panel.txt"
if not os.path.exists(panel_fn):
    raw = L.http(PANEL_URL, tag="panel")
    open(panel_fn, "wb").write(raw)

panel = {}
for line in open(panel_fn):
    if line.startswith("sample"):
        continue
    f = line.strip().split("\t")
    if len(f) >= 3:
        panel[f[0]] = f[2]

# 2) Fetch 1000G header for AFR and OOA (EUR+EAS+SAS) sample column indices
hdr_buf = L.http(G1K_URL % "22", 0, 120000, tag="1kg_hdr")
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
print(f"1000G samples: {len(afr_cols)} AFR ({n_afr_hap} haps), {len(ooa_cols)} OOA ({n_ooa_hap} haps)", flush=True)

# 3) Download & cache all 66 .tbi indexes in parallel (4 workers)
def ensure_tbi(kind, url_tpl, ch):
    fn = f"{IDX}{kind}_chr{ch}.tbi"
    if not os.path.exists(fn):
        raw = L.http(url_tpl % ch + ".tbi", tag=f"tbi_{kind}_{ch}")
        open(fn, "wb").write(gzip.decompress(raw))
    return kind, ch, L.parse_tbi(open(fn, "rb").read())

tbi = {"1kg": {}, "den": {}, "vin": {}}
tasks = []
with ThreadPoolExecutor(max_workers=4) as ex:
    for ch in CHROMS:
        tasks.append(ex.submit(ensure_tbi, "1kg", G1K_URL, ch))
        tasks.append(ex.submit(ensure_tbi, "den", DEN_URL, ch))
        tasks.append(ex.submit(ensure_tbi, "vin", VIN_URL, ch))
    for fut in as_completed(tasks):
        k, ch, parsed = fut.result()
        tbi[k][ch] = parsed
print(f"Loaded 66 .tbi indexes in {time.time()-t0:.1f}s ({L.used()/1e6:.2f} MB)", flush=True)

# 4) Build the 460-locus Tier 1 plan from cached sites_2kb.npz
z = np.load("/workspace/ghost-dna/followup/stageZ5/results/sites_2kb.npz")

def pick_loci(nb, col, thresh, min_snv):
    out = []
    for ch in CHROMS:
        arr = z["chr" + ch].astype(np.int32)
        cs = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(arr, axis=0)])
        w = cs[nb:] - cs[:-nb]
        v = w[:, col]
        idx = np.where((v >= thresh) & (w[:, 0] >= min_snv))[0]
        if len(idx) == 0:
            continue
        order = idx[np.argsort(-v[idx])]
        taken = []
        for i in order:
            if all(abs(i - t) >= nb for t in taken):
                taken.append(i)
                out.append({
                    "ch": ch,
                    "pos0": int(i * 2000),
                    "pos1": int((i + nb) * 2000),
                    "win_kb": nb * 2,
                    "afr10_ooa0": int(w[i, 1]),
                    "afr08_ooa0": int(w[i, 2]),
                    "afr08_ooa01": int(w[i, 3]),
                    "n_snv": int(w[i, 0]),
                })
    return out

def overlaps(a, b):
    return a["ch"] == b["ch"] and not (a["pos1"] <= b["pos0"] or b["pos1"] <= a["pos0"])

plan = []
for src, lst in [
    ("34kb_afr10_ge50", pick_loci(17, 1, 50, 150)),
    ("20kb_afr10_ge42", pick_loci(10, 1, 42, 100)),
    ("34kb_afr08_ge65", pick_loci(17, 2, 65, 150)),
]:
    for it in lst:
        if not any(overlaps(it, u) for u in plan):
            it["source"] = src
            it["id"] = f"{src}_chr{it['ch']}_{it['pos0']}"
            plan.append(it)

# Add exact positive-control reference loci
plan.append({
    "id": "CTRL_chr10_D", "source": "CTRL", "ch": "10",
    "pos0": 66424408, "pos1": 66458668, "win_kb": 34,
    "afr10_ooa0": 87, "afr08_ooa0": 90, "afr08_ooa01": 97, "n_snv": -1
})
plan.append({
    "id": "CTRL_MUC7", "source": "CTRL", "ch": "4",
    "pos0": 71338000, "pos1": 71372000, "win_kb": 34,
    "afr10_ooa0": 4, "afr08_ooa0": 7, "afr08_ooa01": 37, "n_snv": -1
})

json.dump({"n_plan": len(plan), "plan": plan}, open(RES + "tier1_plan.json", "w"), indent=1)

OUT_JSONL = RES + "tier1_eval.jsonl"
done_ids = set()
if os.path.exists(OUT_JSONL):
    for line in open(OUT_JSONL):
        if line.strip():
            done_ids.add(json.loads(line)["id"])
todo = [x for x in plan if x["id"] not in done_ids]
print(f"Tier 1 plan: {len(plan)} loci ({len(done_ids)} done, {len(todo)} todo)", flush=True)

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
    state = np.zeros(Llen, dtype=np.uint8)  # 0=nocall, 1=0/0, 2=0/1, 3=1/1
    alt_code = np.zeros(Llen, dtype=np.uint8)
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
    return state, alt_code

def eval_locus(item):
    ch = item["ch"]
    s = item["pos0"]
    e = item["pos1"]
    min_call = 8000 if item["win_kb"] <= 20 else 12000

    den_raw = fetch_range_text(DEN_URL % ch, tbi["den"][ch], ch, s, e, f"den_{item['id']}")
    vin_raw = fetch_range_text(VIN_URL % ch, tbi["vin"][ch], ch, s, e, f"vin_{item['id']}")
    den_st, den_alt = parse_archaic(den_raw, s, e)
    vin_st, vin_alt = parse_archaic(vin_raw, s, e)

    joint_mask = (den_st > 0) & (vin_st > 0)
    call_joint = int(joint_mask.sum())
    if call_joint < min_call:
        out = dict(item)
        out["call_joint"] = call_joint
        out["skip"] = "low_call"
        return out

    # Base distance of REF sequence to Den and Vin across jointly callable sites
    base_den_ref = float(((den_st == 3) & joint_mask).sum() + 0.5 * ((den_st == 2) & joint_mask).sum())
    base_vin_ref = float(((vin_st == 3) & joint_mask).sum() + 0.5 * ((vin_st == 2) & joint_mask).sum())
    # Distance between Den and Vin across jointly callable sites
    d_dv = 0.0
    m_d3 = (den_st == 3) & joint_mask
    m_d2 = (den_st == 2) & joint_mask
    m_d1 = (den_st == 1) & joint_mask
    m_v3 = (vin_st == 3) & joint_mask
    m_v2 = (vin_st == 2) & joint_mask
    m_v1 = (vin_st == 1) & joint_mask
    d_dv += float((m_d1 & m_v3).sum() + (m_d3 & m_v1).sum())
    d_dv += 0.5 * float((m_d1 & m_v2).sum() + (m_d2 & m_v1).sum() + (m_d3 & m_v2).sum() + (m_d2 & m_v3).sum())
    d_dv += float(((m_d3 & m_v3) & (den_alt != vin_alt)).sum())
    d_dv += 0.5 * float(((m_d2 & m_v2) & (den_alt == vin_alt)).sum())
    d_dv += 0.75 * float(((m_d2 & m_v2) & (den_alt != vin_alt)).sum())
    d_dv += 0.5 * float(((m_d3 & m_v2) & (den_alt != vin_alt)).sum() + ((m_d2 & m_v3) & (den_alt != vin_alt)).sum())
    d_den_vin = d_dv * 10000.0 / call_joint

    # Fetch 1000G Phase 3 genotypes
    g1k_raw = fetch_range_text(G1K_URL % ch, tbi["1kg"][ch], ch, s, e, f"1kg_{item['id']}")

    afr_rows = []
    ooa_rows = []
    delta_den_list = []
    delta_vin_list = []
    afr_priv_dir = []  # +1 if ALT is Africa-private, -1 if REF is Africa-private, 0 otherwise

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
        if not joint_mask[idx]:
            continue
        ref = f[3]
        alt = f[4]
        if len(ref) != 1 or len(alt) != 1 or ref not in BASE2CODE or alt not in BASE2CODE:
            continue
        ac = BASE2CODE[alt]

        # Extract AFR and OOA haplotypes quickly
        # f[9:] are "0|0", "0|1", "1|0", "1|1"
        gts = f[9:]
        afr_h = np.empty(n_afr_hap, dtype=np.uint8)
        for j, ci in enumerate(afr_cols):
            g = gts[ci]
            afr_h[2 * j] = 1 if g[0] == 49 else 0
            afr_h[2 * j + 1] = 1 if g[2] == 49 else 0
        af_afr = float(afr_h.mean())

        ooa_h = np.empty(n_ooa_hap, dtype=np.uint8)
        for j, ci in enumerate(ooa_cols):
            g = gts[ci]
            ooa_h[2 * j] = 1 if g[0] == 49 else 0
            ooa_h[2 * j + 1] = 1 if g[2] == 49 else 0
        af_ooa = float(ooa_h.mean())

        if af_afr == 0.0 and af_ooa == 0.0:
            continue

        # Delta distance to Den and Vin when human carries ALT (1) instead of REF (0)
        ds = den_st[idx]
        if ds == 1:
            dd = 1.0
        elif ds == 2:
            dd = 0.0 if den_alt[idx] == ac else 0.5
        else:  # ds == 3
            dd = -1.0 if den_alt[idx] == ac else 0.0

        vs = vin_st[idx]
        if vs == 1:
            dv = 1.0
        elif vs == 2:
            dv = 0.0 if vin_alt[idx] == ac else 0.5
        else:
            dv = -1.0 if vin_alt[idx] == ac else 0.0

        afr_rows.append(afr_h)
        ooa_rows.append(ooa_h)
        delta_den_list.append(dd)
        delta_vin_list.append(dv)

        # Africa-private marker check (allow <= 1% OOA leakage for minor MENA spillover)
        if af_afr >= 0.025 and af_ooa <= 0.01:
            afr_priv_dir.append(1)
        elif af_afr <= 0.975 and af_ooa >= 0.99:
            afr_priv_dir.append(-1)
        else:
            afr_priv_dir.append(0)

    n_poly = len(afr_rows)
    if n_poly < 30:
        out = dict(item)
        out["call_joint"] = call_joint
        out["n_poly"] = n_poly
        out["skip"] = "few_poly"
        return out

    A = np.vstack(afr_rows).astype(np.float32)  # (n_poly, n_afr_hap)
    O = np.vstack(ooa_rows).astype(np.float32)  # (n_poly, n_ooa_hap)
    dd_arr = np.array(delta_den_list, dtype=np.float32)
    dv_arr = np.array(delta_vin_list, dtype=np.float32)
    priv_dir = np.array(afr_priv_dir, dtype=np.int8)

    # Full-callable distance of every AFR and OOA haplotype to Den and Vin (diffs / 10 kb)
    scale = 10000.0 / call_joint
    dist_afr_den = (base_den_ref + dd_arr @ A) * scale
    dist_afr_vin = (base_vin_ref + dv_arr @ A) * scale
    dist_ooa_den = (base_den_ref + dd_arr @ O) * scale
    dist_ooa_vin = (base_vin_ref + dv_arr @ O) * scale

    # Identify coherent Africa-private minor haplotype cluster (Blk) vs ordinary Africans (OrdA)
    priv_idx = np.where(priv_dir != 0)[0]
    n_priv = len(priv_idx)
    if n_priv < 15:
        out = dict(item)
        out["call_joint"] = call_joint
        out["n_poly"] = n_poly
        out["n_priv"] = n_priv
        out["skip"] = "few_priv"
        return out

    P_afr = A[priv_idx].copy()
    P_ooa = O[priv_idx].copy()
    flip = priv_dir[priv_idx] == -1
    P_afr[flip] = 1.0 - P_afr[flip]
    P_ooa[flip] = 1.0 - P_ooa[flip]

    # Use top singular vector on Africa-private sites to isolate the dominant coherent block
    # (prevents mixing two unrelated Africa-private haplotypes in the same window)
    P_centered = P_afr - P_afr.mean(axis=1, keepdims=True)
    # Power iteration for top left singular vector (weights over SNVs)
    u = np.ones(n_priv, dtype=np.float32)
    for _ in range(12):
        v_vec = P_centered.T @ u
        nv = np.linalg.norm(v_vec)
        if nv < 1e-8:
            break
        u = P_centered @ v_vec
        nu = np.linalg.norm(u)
        if nu < 1e-8:
            break
        u /= nu
    # Orient u so positive loadings correspond to carrying Africa-private alleles
    if u.sum() < 0:
        u = -u
    core_mask = u > (0.25 * u.max())
    if core_mask.sum() < 10:
        core_mask = np.ones(n_priv, dtype=bool)
    n_core_priv = int(core_mask.sum())

    score_afr = P_afr[core_mask].mean(axis=0)
    score_ooa = P_ooa[core_mask].mean(axis=0)

    # Bimodal split: Blk = haplotypes carrying >= 50% of the core Africa-private block
    # (or >= 0.45 * p99 if block is slightly recombined at edges)
    p99 = float(np.percentile(score_afr, 99))
    thr = max(0.35, 0.50 * p99)
    blk_mask = score_afr >= thr
    ord_mask = score_afr <= 0.15
    n_blk = int(blk_mask.sum())
    n_ord = int(ord_mask.sum())
    f_blk_afr = n_blk / n_afr_hap
    f_blk_ooa = float((score_ooa >= thr).mean())

    if n_blk < 10 or n_ord < 100:
        out = dict(item)
        out["call_joint"] = call_joint
        out["n_poly"] = n_poly
        out["n_priv"] = n_priv
        out["n_blk"] = n_blk
        out["skip"] = "no_clean_cluster"
        return out

    # Exact mean pairwise full-callable distance between Blk and OrdA (diffs / 10 kb)
    p_blk = A[:, blk_mask].mean(axis=1)
    p_ord = A[:, ord_mask].mean(axis=1)
    d_blk_ord = float((p_blk * (1.0 - p_ord) + (1.0 - p_blk) * p_ord).sum()) * scale
    # Internal diversity within Blk and within OrdA
    d_blk_blk = float((2.0 * p_blk * (1.0 - p_blk)).sum()) * scale
    d_ord_ord = float((2.0 * p_ord * (1.0 - p_ord)).sum()) * scale

    d_blk_den = float(dist_afr_den[blk_mask].mean())
    d_ord_den = float(dist_afr_den[ord_mask].mean())
    d_ooa_den = float(dist_ooa_den.mean())
    d_blk_vin = float(dist_afr_vin[blk_mask].mean())
    d_ord_vin = float(dist_afr_vin[ord_mask].mean())
    d_ooa_vin = float(dist_ooa_vin.mean())

    den_adv = d_ord_den - d_blk_den
    vin_adv = d_ord_vin - d_blk_vin
    den_vs_vin = d_blk_vin - d_blk_den  # >0: closer to Den; <0: closer to Vin

    # Preliminary classification
    if den_adv >= 6.0 and vin_adv < 4.0 and den_vs_vin >= 4.0:
        arch_type = "Denisovan-specific"
    elif vin_adv >= 6.0 and den_adv < 4.0 and den_vs_vin <= -4.0:
        arch_type = "Neanderthal-specific"
    elif den_adv >= 6.0 and vin_adv >= 6.0:
        if den_vs_vin >= 5.0:
            arch_type = "Denisovan-leaning"
        elif den_vs_vin <= -5.0:
            arch_type = "Neanderthal-leaning"
        else:
            arch_type = "Both-archaic"
    elif den_adv >= 6.0 or vin_adv >= 6.0:
        arch_type = "Denisovan-leaning" if den_vs_vin > 0 else "Neanderthal-leaning"
    else:
        arch_type = "Neither/Ghost"

    out = dict(item)
    out.update({
        "call_joint": call_joint,
        "n_poly": n_poly,
        "n_priv": n_priv,
        "n_core_priv": n_core_priv,
        "n_blk": n_blk,
        "f_blk_afr": round(f_blk_afr, 4),
        "f_blk_ooa": round(f_blk_ooa, 5),
        "d_blk_ord": round(d_blk_ord, 2),
        "d_blk_blk": round(d_blk_blk, 2),
        "d_ord_ord": round(d_ord_ord, 2),
        "d_blk_den": round(d_blk_den, 2),
        "d_ord_den": round(d_ord_den, 2),
        "d_ooa_den": round(d_ooa_den, 2),
        "d_blk_vin": round(d_blk_vin, 2),
        "d_ord_vin": round(d_ord_vin, 2),
        "d_ooa_vin": round(d_ooa_vin, 2),
        "d_den_vin": round(d_den_vin, 2),
        "den_adv": round(den_adv, 2),
        "vin_adv": round(vin_adv, 2),
        "den_vs_vin": round(den_vs_vin, 2),
        "arch_type": arch_type,
    })
    return out

completed = 0
errors = 0
with open(OUT_JSONL, "a") as out_f:
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(eval_locus, it): it for it in todo}
        for fut in as_completed(futs):
            it = futs[fut]
            try:
                res = fut.result()
                with LOCK:
                    out_f.write(json.dumps(res) + "\n")
                    out_f.flush()
                completed += 1
                if completed % 50 == 0 or completed == len(todo):
                    print(f"Progress: {completed}/{len(todo)} done ({errors} errs) | {L.used()/1e6:.1f} MB | {time.time()-t0:.0f}s", flush=True)
            except L.BudgetStop:
                print(f"BUDGET STOP reached at {L.used()/1e6:.1f} MB after {completed} loci!", flush=True)
                break
            except Exception as ex_err:
                errors += 1
                print(f"ERR {it['id']}: {ex_err}", flush=True)

print(f"Tier 1 finished in {time.time()-t0:.1f}s | {completed} newly evaluated | {errors} errors | Total bytes: {L.used()/1e6:.2f} MB", flush=True)
