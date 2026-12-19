import sys, os, gzip, json, urllib.request, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
LOG = Z5 + "bytes_Z5.log"
L.LOG = LOG
L.LIMIT = 4_950_000_000

G1K_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
VIN_URL = L.VIN # Vindija 33.19 Neanderthal hg19
BASE2CODE = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}

prelim = json.load(open(Z5 + "results/stageZ5_prelim_summary.json"))
# Deduplicate all hits from hits_A3, hits_A5_0, hits_B3_div + CTRL_chr10_D
evals = {json.loads(l)["id"]: json.loads(l) for l in open(Z5 + "results/candidates_eval.jsonl") if l.strip()}
hit_map = {}
for h in prelim["hits_A3"] + prelim["hits_A5_0"] + prelim["hits_B3_div"]:
    hit_map[h["id"]] = h
if "CTRL_chr10_D" in evals:
    hit_map["CTRL_chr10_D"] = evals["CTRL_chr10_D"]

hits = list(hit_map.values())
print(f"Checking Vindija Neanderthal + UCSC SegDups + Recomb on {len(hits)} loci...", flush=True)

# Load 1000G panel + header
panel = {}
for line in open(Z5 + "scratch/1kg_panel.txt"):
    if line.startswith("sample"): continue
    f = line.strip().split("\t"); panel[f[0]] = f[2]

tbi_1kg = {}
tbi_vin = {}
def get_tbi_1kg(ch):
    if ch not in tbi_1kg:
        tbi_1kg[ch] = L.parse_tbi(open(Z5 + f"scratch/idx/1kg_chr{ch}.tbi", "rb").read())
    return tbi_1kg[ch]

def get_tbi_vin(ch):
    if ch not in tbi_vin:
        fn = Z5 + f"scratch/idx/vin_chr{ch}.tbi"
        if not os.path.exists(fn):
            raw = L.http(VIN_URL % ch + ".tbi", tag=f"tbi_vin_{ch}")
            open(fn, "wb").write(gzip.decompress(raw))
        tbi_vin[ch] = L.parse_tbi(open(fn, "rb").read())
    return tbi_vin[ch]

hdr_buf = L.http(G1K_URL % "22", 0, 120000, tag="1kg_hdr3")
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

def fetch_range(url, tbi, ch, s, e, tag):
    lin = tbi[ch][1]
    v0 = lin[min(s >> 14, len(lin)-1)]
    ei = min((e >> 14) + 1, len(lin)-1)
    a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 400000)
    target = est + 70000
    texts = []; first = True; nxt = a
    for _ in range(6):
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

def ucsc_json(url, tag):
    req = urllib.request.Request(url, headers={"User-Agent": "GhostDNA/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        raw = resp.read()
    with open(LOG, "a") as f:
        f.write(f"{len(raw)}\t{tag}\tucsc\n")
    return json.loads(raw)

catalog = []
print(f"{'id':<26} {'hg19':<22} {'p10A_Den':>8} {'p10A_Vin':>8} {'p10B_Den':>8} {'p10B_Vin':>8} {'class':<14} {'segdup':>6} {'cM/Mb':>6}", flush=True)
for h in hits:
    ch = h["ch"]; s = h["pos0"]; e = h["pos1"]; Llen = e - s + 1
    # 1) Vindija Neanderthal
    vin_raw = fetch_range(VIN_URL % ch, get_tbi_vin(ch), ch, s, e, f"vin_{h['id']}")
    vin_state = np.zeros(Llen, dtype=np.uint8)
    vin_alt = np.zeros(Llen, dtype=np.uint8)
    v_call = 0; v_alt_sum2 = 0
    for line in vin_raw.split(b"\n"):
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
            vin_state[idx] = 1; v_call += 1
        else:
            als = [ref] + [x for x in f[4].split(b",") if x != b"."]
            sep = b"/" if b"/" in gt else b"|"
            parts = gt.split(sep)
            if len(parts) != 2: continue
            try: a1 = als[int(parts[0])]; a2 = als[int(parts[1])]
            except Exception: continue
            if len(a1) != 1 or len(a2) != 1 or a1 not in BASE2CODE or a2 not in BASE2CODE: continue
            nonrefs = [x for x in (a1, a2) if x != ref]
            if len(nonrefs) == 0:
                vin_state[idx] = 1; v_call += 1
            elif len(set(nonrefs)) == 1:
                st = 2 if len(nonrefs) == 1 else 3
                vin_state[idx] = st; vin_alt[idx] = BASE2CODE[nonrefs[0]]
                v_call += 1; v_alt_sum2 += (1 if st == 2 else 2)

    g1k_raw = fetch_range(G1K_URL % ch, get_tbi_1kg(ch), ch, s, e, f"1kgv_{h['id']}")
    d2_afr_v = np.zeros(len(afr_cols)*2, dtype=np.int32)
    v_in1k = 0
    for line in g1k_raw.split(b"\n"):
        if not line or line[0] == 35: continue
        parts = line.split(b"\t", 9)
        if len(parts) < 10: continue
        pos = int(parts[1])
        if pos < s: continue
        if pos > e: break
        ref = parts[3]; alt = parts[4]
        if len(ref) != 1 or len(alt) != 1 or ref not in BASE2CODE or alt not in BASE2CODE: continue
        st = int(vin_state[pos - s])
        if st == 0: continue
        da = int(vin_alt[pos - s]); ac = BASE2CODE[alt]
        if st == 2: v_in1k += 1
        elif st == 3: v_in1k += 2
        if st == 1: c0, c1 = 0, 2
        elif st == 2: c0, c1 = 1, (1 if da == ac else 2)
        else: c0, c1 = 2, (0 if da == ac else 2)
        if c0 == c1:
            if c0 > 0: d2_afr_v += c0
            continue
        gt_b = parts[9]
        if len(gt_b) == 4 * 2504 - 1:
            arr = np.frombuffer(gt_b + b"\n", dtype=np.uint8).reshape(2504, 4)
            ha = arr[afr_cols]
            d2_afr_v[0::2] += np.where(ha[:, 0] == 49, c1, c0)
            d2_afr_v[1::2] += np.where(ha[:, 2] == 49, c1, c0)
        else:
            gts = gt_b.split(b"\t")
            for i, col in enumerate(afr_cols):
                g = gts[col]
                d2_afr_v[2*i] += c1 if g[0] == 49 else c0
                d2_afr_v[2*i+1] += c1 if g[2] == 49 else c0

    priv_v = v_alt_sum2 - v_in1k
    rA_v = ((d2_afr_v + priv_v) * 0.5) / max(v_call / 10000.0, 0.1)
    rB_v = (d2_afr_v * 0.5) / 3.4
    p10A_v = round(float(np.percentile(rA_v, 10)), 2)
    p10B_v = round(float(np.percentile(rB_v, 10)), 2)

    # Classify Denisovan vs Neanderthal specificity using Metric B (and A)
    # Use Metric A if both reasonable, else compare both:
    diff_A = p10A_v - h["A_p10_afr"]
    diff_B = p10B_v - h["B_p10_afr"]
    if diff_A >= 2.0 and diff_B >= 1.5:
        arch_cls = "Den-closer"
    elif diff_A <= -2.0 and diff_B <= -1.5:
        arch_cls = "Nea-closer"
    else:
        arch_cls = "Both/general"

    # 2) UCSC SegDups + Recombination rate (recombRate hg19)
    segdup = False
    recomb = -1.0
    try:
        sd = ucsc_json(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=genomicSuperDups;chrom=chr{ch};start={s};end={e}", f"ucsc_sd_{h['id']}")
        segdup = len(sd.get("genomicSuperDups", [])) > 0
    except Exception:
        pass
    try:
        rc = ucsc_json(f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track=recombRate;chrom=chr{ch};start={max(0,s-500000)};end={e+500000}", f"ucsc_rc_{h['id']}")
        items = rc.get("recombRate", [])
        if items:
            vals = [float(x.get("decodeAvg", x.get("marshfieldAvg", 0))) for x in items if float(x.get("decodeAvg", 0)) >= 0]
            if vals: recomb = round(float(np.mean(vals)), 2)
    except Exception:
        pass

    row = dict(h)
    row.update({"vin_call_bp": v_call, "vin_A_p10": p10A_v, "vin_B_p10": p10B_v, "arch_class": arch_cls, "segdup": segdup, "recomb_cM_Mb": recomb})
    catalog.append(row)
    print(f"{h['id']:<26} chr{ch}:{s}-{e:<10} {h['A_p10_afr']:8.2f} {p10A_v:8.2f} {h['B_p10_afr']:8.2f} {p10B_v:8.2f} {arch_cls:<14} {str(segdup):>6} {recomb:6.2f}", flush=True)

json.dump(catalog, open(Z5 + "results/hits_catalog.json", "w"), indent=2)
# Also write compact TSV
with open(Z5 + "results/hits_catalog.tsv", "w") as f:
    cols = ["id","stratum","ch","pos0","pos1","call_bp","afr10_ooa0","A_fafr_3.0","A_fooa_3.0","A_fafr_5.0","A_fooa_5.0","A_p10_afr","A_med_afr","vin_A_p10","B_fafr_3.0","B_fooa_3.0","B_p10_afr","B_med_afr","vin_B_p10","arch_class","segdup","recomb_cM_Mb","B_bimodal"]
    f.write("\t".join(cols) + "\n")
    for r in catalog:
        f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
print(f"Done! Total Stage Z5 bytes used: {L.used()/1e6:.2f} MB", flush=True)
