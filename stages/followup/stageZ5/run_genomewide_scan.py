import sys, os, time, gzip, json, threading, numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
LOG = Z5 + "bytes_Z5.log"

# Remove the double-counted aborted_sites_stream_chr1_5 line (since the background stream completed and logged its full 1.458 GB)
if os.path.exists(LOG):
    lines = [l for l in open(LOG) if "aborted_sites_stream_chr1_5" not in l]
    open(LOG, "w").writelines(lines)

L.LOG = LOG
L.LIMIT = 4_920_000_000 # strict hard cap < 5.0 GB

G1K_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
DEN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
CHROMS = [str(i) for i in range(1, 23)]
BASE2CODE = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}
LOCK = threading.Lock()

# 1) Load 1000G panel & header column indices
panel = {}
for line in open(Z5 + "scratch/1kg_panel.txt"):
    if line.startswith("sample"): continue
    f = line.strip().split("\t")
    panel[f[0]] = f[2]

hdr_buf = L.http(G1K_URL % "22", 0, 120000, tag="1kg_hdr2")
hdr_txt = b"".join(dd for _, _, dd in L.bgzf_iter2(hdr_buf)).decode("utf-8", "ignore")
afr_cols = []; ooa_cols = []
for line in hdr_txt.split("\n"):
    if line.startswith("#CHROM"):
        hdr = line.strip().split("\t")[9:]
        for idx, sm in enumerate(hdr):
            sp = panel.get(sm, "")
            if sp == "AFR": afr_cols.append(idx)
            elif sp in ("EUR", "EAS", "SAS"): ooa_cols.append(idx)
        break
afr_cols = np.array(afr_cols, dtype=np.int32)
ooa_cols = np.array(ooa_cols, dtype=np.int32)

# 2) Load all 44 cached .tbi indexes
tbi_1kg = {ch: L.parse_tbi(open(Z5 + f"scratch/idx/1kg_chr{ch}.tbi", "rb").read()) for ch in CHROMS}
tbi_den = {ch: L.parse_tbi(open(Z5 + f"scratch/idx/den_chr{ch}.tbi", "rb").read()) for ch in CHROMS}

# 3) Build the exact 757-window stratified plan (deterministic seed)
z = np.load(Z5 + "results/sites_2kb.npz")
rng = np.random.default_rng(20261217)

def extract_merged_loci(lo, hi, exclude_mask_by_ch=None):
    loci = []
    for ch in CHROMS:
        arr = z["chr" + ch].astype(np.int32)
        cs = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(arr, axis=0)])
        w = cs[17:] - cs[:-17]
        v = w[:, 1]
        nsnv = w[:, 0]
        mask = (v >= lo) & (v <= hi) & (nsnv >= 200)
        if exclude_mask_by_ch is not None:
            mask &= ~exclude_mask_by_ch[ch]
        idx = np.where(mask)[0]
        if len(idx) == 0: continue
        splits = np.where(np.diff(idx) > 17)[0]
        groups = np.split(idx, splits + 1)
        for g in groups:
            best_i = int(g[np.argmax(v[g])])
            loci.append({
                "ch": ch, "pos0": best_i * 2000, "pos1": best_i * 2000 + 34000,
                "afr10_ooa0": int(v[best_i]), "afr08_ooa0": int(w[best_i, 2]),
                "afr08_ooa01": int(w[best_i, 3]), "n_snv": int(nsnv[best_i]),
            })
    return loci

excl = {ch: np.zeros(len(z["chr" + ch]) - 16, dtype=bool) for ch in CHROMS}
def mark_excl(loci):
    for l in loci:
        ch = l["ch"]
        i0 = max(0, l["pos0"] // 2000 - 17)
        i1 = min(len(excl[ch]), l["pos0"] // 2000 + 34)
        excl[ch][i0:i1] = True

s0_all = extract_merged_loci(50, 999999); mark_excl(s0_all)
s1_all = extract_merged_loci(40, 49, excl); mark_excl(s1_all)
s2_all = extract_merged_loci(20, 39, excl); mark_excl(s2_all)
s3_all = extract_merged_loci(10, 19, excl); mark_excl(s3_all)

s4_pool = []
for ch in CHROMS:
    arr = z["chr" + ch].astype(np.int32)
    cs = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(arr, axis=0)])
    w = cs[17:] - cs[:-17]
    for i in range(0, len(w), 17):
        if not excl[ch][i] and w[i, 1] < 10 and w[i, 0] >= 200:
            s4_pool.append({
                "ch": ch, "pos0": i * 2000, "pos1": i * 2000 + 34000,
                "afr10_ooa0": int(w[i, 1]), "afr08_ooa0": int(w[i, 2]),
                "afr08_ooa01": int(w[i, 3]), "n_snv": int(w[i, 0]),
            })

strata_totals = {
    "S0_ge50": len(s0_all),
    "S1_40_49": len(s1_all),
    "S2_20_39": len(s2_all),
    "S3_10_19": len(s3_all),
    "S4_lt10": len(s4_pool),
}
print("Disjoint strata genome-wide totals:", strata_totals, flush=True)

s1_samp = [s1_all[i] for i in rng.choice(len(s1_all), size=min(100, len(s1_all)), replace=False)]
s2_samp = [s2_all[i] for i in rng.choice(len(s2_all), size=min(150, len(s2_all)), replace=False)]
s3_samp = [s3_all[i] for i in rng.choice(len(s3_all), size=min(100, len(s3_all)), replace=False)]
s4_samp = [s4_pool[i] for i in rng.choice(len(s4_pool), size=min(100, len(s4_pool)), replace=False)]

plan = []
for sname, items in [("S0_ge50", s0_all), ("S1_40_49", s1_samp), ("S2_20_39", s2_samp), ("S3_10_19", s3_samp), ("S4_lt10", s4_samp)]:
    for it in items:
        it = dict(it); it["stratum"] = sname; it["id"] = f"{sname}_chr{it['ch']}_{it['pos0']}"
        plan.append(it)

targets = json.load(open("/workspace/ghost-dna/followup/stageZ4/results/targets.json"))
for t in targets:
    if t["kind"] == "African-only":
        plan.append({
            "id": f"CTRL_{t['name']}", "stratum": "CTRL", "ch": t["ch"],
            "pos0": t["s19"], "pos1": t["s19"] + 34000,
            "afr10_ooa0": -1, "afr08_ooa0": -1, "afr08_ooa01": -1, "n_snv": -1
        })

json.dump({"strata_totals": strata_totals, "n_plan": len(plan), "plan": plan},
          open(Z5 + "results/stratified_plan.json", "w"), indent=1)

# Load any already-evaluated IDs so script is resumable
OUT_JSONL = Z5 + "results/candidates_eval.jsonl"
done_ids = set()
if os.path.exists(OUT_JSONL):
    for line in open(OUT_JSONL):
        if line.strip():
            done_ids.add(json.loads(line)["id"])
todo = [x for x in plan if x["id"] not in done_ids]
print(f"Plan: {len(plan)} windows ({len(done_ids)} already done, {len(todo)} todo). Bytes used: {L.used()/1e6:.1f} MB", flush=True)

def fetch_range_text(url, tbi, ch, s, e, tag):
    lin = tbi[ch][1]
    v0 = lin[min(s >> 14, len(lin)-1)]
    ei = min((e >> 14) + 1, len(lin)-1)
    a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 400000)
    target = est + 70000
    # single-shot with retry if last pos < e
    texts = []; first = True; nxt = a
    for loop in range(6):
        buf = L.http(url, nxt, target, tag=tag)
        cons = 0; eof = False
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs
            if len(dd) == 0: eof = True; break
            if first: dd = dd[v0 & 0xffff:]; first = False
            texts.append(dd)
        if eof or len(buf) < target - nxt + 1 or cons == 0: break
        if L.last_pos(b"".join(texts[-2:])) >= e: break
        nxt += cons; target = nxt + 300000
    return b"".join(texts)

def eval_window(item):
    ch = item["ch"]; s = item["pos0"]; e = item["pos1"]
    Llen = e - s + 1
    # 1) Fetch Altai Denisovan over [s, e]
    den_raw = fetch_range_text(DEN_URL % ch, tbi_den[ch], ch, s, e, f"den_{item['id']}")
    den_state = np.zeros(Llen, dtype=np.uint8)
    den_alt = np.zeros(Llen, dtype=np.uint8)
    n_call = 0; den_alt_sum2 = 0
    for line in den_raw.split(b"\n"):
        if not line or line[0] == 35: continue
        f = line.split(b"\t", 10)
        if len(f) < 10: continue
        pos = int(f[1])
        if pos < s: continue
        if pos > e: break
        ref = f[3]
        if len(ref) != 1 or ref not in BASE2CODE: continue
        gt_f = f[9]; ci = gt_f.find(b":")
        gt = gt_f[:ci] if ci >= 0 else gt_f.strip()
        if b"." in gt: continue
        idx = pos - s
        if gt == b"0/0" or gt == b"0|0":
            den_state[idx] = 1; n_call += 1
        else:
            als = [ref] + [x for x in f[4].split(b",") if x != b"."]
            sep = b"/" if b"/" in gt else b"|"
            parts = gt.split(sep)
            if len(parts) != 2: continue
            try:
                a1 = als[int(parts[0])]; a2 = als[int(parts[1])]
            except Exception: continue
            if len(a1) != 1 or len(a2) != 1 or a1 not in BASE2CODE or a2 not in BASE2CODE: continue
            nonrefs = [x for x in (a1, a2) if x != ref]
            if len(nonrefs) == 0:
                den_state[idx] = 1; n_call += 1
            elif len(set(nonrefs)) == 1:
                st = 2 if len(nonrefs) == 1 else 3
                den_state[idx] = st; den_alt[idx] = BASE2CODE[nonrefs[0]]
                n_call += 1; den_alt_sum2 += (1 if st == 2 else 2)

    if n_call < 15000:
        out = dict(item); out["call_bp"] = n_call; out["skip"] = "low_call"
        return out

    # 2) Fetch 1000G Phase 3 genotypes over [s, e]
    g1k_raw = fetch_range_text(G1K_URL % ch, tbi_1kg[ch], ch, s, e, f"1kg_{item['id']}")
    d2_afr = np.zeros(len(afr_cols) * 2, dtype=np.int32)
    d2_ooa = np.zeros(len(ooa_cols) * 2, dtype=np.int32)
    den_in1k = 0; n_poly_called = 0
    for line in g1k_raw.split(b"\n"):
        if not line or line[0] == 35: continue
        parts = line.split(b"\t", 9)
        if len(parts) < 10: continue
        pos = int(parts[1])
        if pos < s: continue
        if pos > e: break
        ref = parts[3]; alt = parts[4]
        if len(ref) != 1 or len(alt) != 1: continue
        if ref not in BASE2CODE or alt not in BASE2CODE: continue
        st = int(den_state[pos - s])
        if st == 0: continue
        n_poly_called += 1
        da = int(den_alt[pos - s]); ac = BASE2CODE[alt]
        if st == 2: den_in1k += 1
        elif st == 3: den_in1k += 2
        if st == 1: c0, c1 = 0, 2
        elif st == 2: c0, c1 = 1, (1 if da == ac else 2)
        else: c0, c1 = 2, (0 if da == ac else 2)
        if c0 == c1:
            if c0 > 0: d2_afr += c0; d2_ooa += c0
            continue
        gt_b = parts[9]
        if len(gt_b) == 4 * 2504 - 1: # note: split('\n') stripped trailing \n!
            # pad 1 byte to reshape (2504, 4)
            arr = np.frombuffer(gt_b + b"\n", dtype=np.uint8).reshape(2504, 4)
            ha = arr[afr_cols]; a1 = (ha[:, 0] == 49); a2 = (ha[:, 2] == 49)
            d2_afr[0::2] += np.where(a1, c1, c0); d2_afr[1::2] += np.where(a2, c1, c0)
            ho = arr[ooa_cols]; o1 = (ho[:, 0] == 49); o2 = (ho[:, 2] == 49)
            d2_ooa[0::2] += np.where(o1, c1, c0); d2_ooa[1::2] += np.where(o2, c1, c0)
        else:
            gts = gt_b.split(b"\t")
            for i, col in enumerate(afr_cols):
                g = gts[col]
                d2_afr[2*i] += c1 if g[0] == 49 else c0
                d2_afr[2*i+1] += c1 if g[2] == 49 else c0
            for i, col in enumerate(ooa_cols):
                g = gts[col]
                d2_ooa[2*i] += c1 if g[0] == 49 else c0
                d2_ooa[2*i+1] += c1 if g[2] == 49 else c0

    priv_den = den_alt_sum2 - den_in1k
    # Metric A: full callable bases
    rA_afr = ((d2_afr + priv_den) * 0.5) / (n_call / 10000.0)
    rA_ooa = ((d2_ooa + priv_den) * 0.5) / (n_call / 10000.0)
    # Metric B: 1000G-polymorphic only, per 34 kb
    rB_afr = (d2_afr * 0.5) / 3.4
    rB_ooa = (d2_ooa * 0.5) / 3.4

    # Bimodal gap check on Metric B (like Stage Z4): close <= 3.0, mid (3.0, 6.0), far >= 6.0
    out = dict(item)
    out.update({
        "call_bp": n_call, "n_poly_called": n_poly_called, "priv_den_diffs": round(priv_den * 0.5, 1),
        "A_fafr_2.2": round(float((rA_afr <= 2.2).mean()), 4), "A_fooa_2.2": round(float((rA_ooa <= 2.2).mean()), 5),
        "A_fafr_3.0": round(float((rA_afr <= 3.0).mean()), 4), "A_fooa_3.0": round(float((rA_ooa <= 3.0).mean()), 5),
        "A_fafr_5.0": round(float((rA_afr <= 5.0).mean()), 4), "A_fooa_5.0": round(float((rA_ooa <= 5.0).mean()), 5),
        "A_p10_afr": round(float(np.percentile(rA_afr, 10)), 2), "A_med_afr": round(float(np.median(rA_afr)), 2), "A_min_ooa": round(float(np.min(rA_ooa)), 2),
        "B_fafr_2.2": round(float((rB_afr <= 2.2).mean()), 4), "B_fooa_2.2": round(float((rB_ooa <= 2.2).mean()), 5),
        "B_fafr_3.0": round(float((rB_afr <= 3.0).mean()), 4), "B_fooa_3.0": round(float((rB_ooa <= 3.0).mean()), 5),
        "B_fafr_5.0": round(float((rB_afr <= 5.0).mean()), 4), "B_fooa_5.0": round(float((rB_ooa <= 5.0).mean()), 5),
        "B_p10_afr": round(float(np.percentile(rB_afr, 10)), 2), "B_med_afr": round(float(np.median(rB_afr)), 2), "B_min_ooa": round(float(np.min(rB_ooa)), 2),
        "B_bimodal": [int((rB_afr <= 3.0).sum()), int(((rB_afr > 3.0) & (rB_afr < 6.0)).sum()), int((rB_afr >= 6.0).sum())],
    })
    return out

t0 = time.time()
done_cnt = 0
err_cnt = 0
with open(OUT_JSONL, "a") as fout:
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(eval_window, it): it["id"] for it in todo}
        for fut in as_completed(futs):
            wid = futs[fut]
            try:
                res = fut.result()
                with LOCK:
                    fout.write(json.dumps(res) + "\n")
                    fout.flush()
                    done_cnt += 1
                    if done_cnt % 100 == 0 or done_cnt == len(todo):
                        print(f"  Progress: {done_cnt}/{len(todo)} ({time.time()-t0:.1f}s), used={L.used()/1e6:.1f} MB", flush=True)
            except Exception as ex_err:
                err_cnt += 1
                print(f"  ERR {wid}: {ex_err}", flush=True)
                if "cap" in str(ex_err).lower() or "limit" in str(ex_err).lower():
                    print("Hit byte limit, stopping cleanly.", flush=True)
                    break

print(f"FINISHED: {done_cnt} evaluated, {err_cnt} errors in {time.time()-t0:.1f}s. Total bytes: {L.used()/1e6:.1f} MB", flush=True)
