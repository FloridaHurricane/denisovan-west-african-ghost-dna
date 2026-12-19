# Stage Z6 Part 3: Fair baseline across 40 random 34.3-kb African windows (from Stage Y2 baseline_windows.json).
# Runs the EXACT same Stage Z4/Z6 callable-bp molecular clock (gnomAD HGDP+1KG African haplotypes,
# Altai Denisovan full snpAD VCF, Vindija 33.19 Neanderthal full snpAD VCF, Ensembl 4-ape EPO alignment).
# UNTESTED HYPOTHESIS WORK. Open data only, free local Python (<= 2 threads).
import os, sys, json, time, gzip, urllib.request, urllib.error, numpy as np, pysam
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z6 = "/workspace/ghost-dna/followup/stageZ6/"
LOG = Z6 + "bytes_Z6.log"
CAP = 1_500_000_000  # 1.5 GB hard cap (well under 2 GB)
SC = Z6 + "scratch/"
os.makedirs(SC + "idx", exist_ok=True)
os.makedirs(Z6 + "results", exist_ok=True)

L = Yl.L; Yl.Y = Z6; Yl.SC = SC; L.LOG = LOG; L.LIMIT = CAP
BR = Yl.BR
# Symlink chain.gz from stageX so we don't redownload it
chain_dst = SC + "chain.gz"
if not os.path.exists(chain_dst):
    os.symlink("/workspace/ghost-dna/followup/stageX/scratch/chain.gz", chain_dst)

MU_MAIN = 0.5e-9
MU_LOW = 1.25e-8 / 29.0
T_DEN_KA = 65.0
T_VIN_KA = 52.0
WIN_LEN = 34260  # exact chr10_D span (64,698,911 - 64,664,651)
VALID = {ord(x) for x in "ACGT"}

# Precompute African haplotype indices in the full gnomAD sample order
# Dt.hid maps full-gnomAD hap indices -> HGDP+1KG clean subset; Dt.AFRICANS is boolean mask over Dt.hid
AFR_FULL_IDX = Dt.hid[Dt.AFRICANS]
OOA_FULL_IDX = Dt.hid[Dt.G["OutOfAfrica"]]
# Deterministic subsample of 200 AFR haplotypes (matches Stage Z4's 200-hap ordA sample)
rng = np.random.default_rng(42)
AFR_SUB = np.sort(rng.choice(AFR_FULL_IDX, 200, replace=False))
print(f"Baseline setup: {len(AFR_FULL_IDX)} total AFR haps, using {len(AFR_SUB)} deterministic AFR haps, window={WIN_LEN} bp", flush=True)

def log_bytes(n, tag, src="ensembl"):
    with open(LOG, "a") as f:
        f.write(f"{n}\t{tag}\t{src}\n")

def fetch_epo_chunk(ch, b, e, tag):
    url = (f"https://rest.ensembl.org/alignment/region/human/{ch}:{b}-{e}"
           "?method=EPO;species_set_group=primates"
           ";display_species_set=homo_sapiens"
           ";display_species_set=pan_troglodytes"
           ";display_species_set=gorilla_gorilla"
           ";display_species_set=pongo_abelii")
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "GhostDNA-research/1.0"})
            with urllib.request.urlopen(req, timeout=45) as resp:
                raw = resp.read()
            log_bytes(len(raw), tag)
            return json.loads(raw)
        except urllib.error.HTTPError as err:
            if err.code == 500 and (e - b) > 5000:
                out = []
                cur = b
                while cur <= e:
                    ce = min(e, cur + 4999)
                    try:
                        out.extend(fetch_epo_chunk(ch, cur, ce, f"{tag}_{cur}"))
                    except Exception:
                        pass
                    cur = ce + 1
                    time.sleep(0.15)
                return out
            if attempt < 2:
                time.sleep(2 * (attempt + 1)); continue
            raise
        except Exception:
            if attempt < 2:
                time.sleep(2 * (attempt + 1)); continue
            raise

def get_ancestral(ch, b, e, nm):
    Llen = e - b + 1
    h_arr = np.zeros(Llen, dtype=np.uint8)
    c_arr = np.zeros(Llen, dtype=np.uint8)
    g_arr = np.zeros(Llen, dtype=np.uint8)
    o_arr = np.zeros(Llen, dtype=np.uint8)
    cur = b
    while cur <= e:
        ce = min(e, cur + 19999)
        blks = fetch_epo_chunk(ch, cur, ce, f"epo_{nm}_{cur}")
        for blk in blks:
            alns = {a["species"]: a for a in blk.get("alignments", [])}
            hs = alns.get("homo_sapiens")
            if not hs or hs.get("strand", 1) != 1: continue
            hseq = hs["seq"].upper()
            cseq = alns.get("pan_troglodytes", {}).get("seq", "").upper()
            gseq = alns.get("gorilla_gorilla", {}).get("seq", "").upper()
            oseq = alns.get("pongo_abelii", {}).get("seq", "").upper()
            pos = hs["start"]
            for i, hb in enumerate(hseq):
                if hb == "-": continue
                if b <= pos <= e:
                    idx = pos - b
                    ob = ord(hb)
                    if ob in VALID: h_arr[idx] = ob
                    if i < len(cseq) and ord(cseq[i]) in VALID: c_arr[idx] = ord(cseq[i])
                    if i < len(gseq) and ord(gseq[i]) in VALID: g_arr[idx] = ord(gseq[i])
                    if i < len(oseq) and ord(oseq[i]) in VALID: o_arr[idx] = ord(oseq[i])
                pos += 1
        cur = ce + 1
        time.sleep(0.15)
    anc = np.zeros(Llen, dtype=np.uint8)
    conf = np.zeros(Llen, dtype=np.uint8)
    for i in range(Llen):
        c, g, o = int(c_arr[i]), int(g_arr[i]), int(o_arr[i])
        if c and c == g and c == o: anc[i] = c; conf[i] = 3
        elif c and (c == g or c == o): anc[i] = c; conf[i] = 2
        elif g and g == o: anc[i] = g; conf[i] = 2
        elif c and g == 0 and o == 0: anc[i] = c; conf[i] = 1
    return h_arr, c_arr, anc, conf

def get_arch(tag, ch, s19, e19, nm):
    L19 = e19 - s19 + 1
    gt = np.full(L19, -1, dtype=np.int8)
    ref_a = np.zeros(L19, dtype=np.uint8)
    alt_a = np.zeros(L19, dtype=np.uint8)
    gq = np.full(L19, -1, dtype=np.int16)
    for p, f in Yl.stream(Yl.ARCH[tag], Yl.tbi(tag, ch), ch, s19, e19, f"{tag}_{nm}"):
        if p < s19 or p > e19: continue
        ref = f[3].decode().upper()
        if len(ref) != 1 or ord(ref) not in VALID: continue
        d = dict(zip(f[8].split(b":"), f[9].split(b":")))
        gstr = d.get(b"GT", b".").decode()
        if "." in gstr: continue
        als = [ref] + [x.upper() for x in f[4].decode().split(",") if x != "."]
        try:
            a1, a2 = [als[int(x)] for x in gstr.replace("|", "/").split("/")]
        except Exception:
            continue
        if len(a1) != 1 or len(a2) != 1 or ord(a1) not in VALID or ord(a2) not in VALID: continue
        idx = p - s19
        ref_a[idx] = ord(ref)
        if a1 == ref and a2 == ref:
            gt[idx] = 0
        else:
            nonrefs = [x for x in (a1, a2) if x != ref]
            if len(set(nonrefs)) > 1: continue
            alt_a[idx] = ord(nonrefs[0])
            gt[idx] = len(nonrefs)
        try: gq[idx] = int(round(float(d.get(b"GQ", b"-1"))))
        except Exception: pass
    return gt, ref_a, alt_a, gq

def get_gnomad_afr_freqs(ch, b38, e38, nm):
    h, rid = Yl.hdr(ch); ix = Yl.csi(ch)
    tmp = SC + f"tmp_{nm}.bcf"
    BR.fetch(Yl.GN % ch, ix, rid, b38, e38, h, tmp, f"gn_{nm}")
    vf = pysam.VariantFile(tmp)
    # Build sample-level index lookup for AFR_SUB (hap idx = 2*s + allele)
    s_idx = AFR_SUB // 2
    a_idx = AFR_SUB % 2
    # unique samples needed
    poly = {}  # off -> (ref_ord, alt_ord, p_alt_afr)
    for rec in vf:
        if rec.pos < b38 or rec.pos > e38: continue
        if len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        r_ord = ord(rec.ref.upper()); a_ord = ord(rec.alts[0].upper())
        if r_ord not in VALID or a_ord not in VALID: continue
        gts = [s["GT"] for s in rec.samples.values()]
        # extract AFR_SUB haplotypes
        vals = []
        ok = True
        for si, ai in zip(s_idx, a_idx):
            g = gts[si]
            if g is None or g[ai] is None or g[ai] < 0 or g[ai] > 1:
                ok = False; break
            vals.append(g[ai])
        if not ok: continue
        poly[int(rec.pos) - b38] = (r_ord, a_ord, float(np.mean(vals)))
    vf.close()
    if os.path.exists(tmp): os.remove(tmp)
    return poly

bw = json.load(open("/workspace/ghost-dna/followup/stageY2/results/baseline_windows.json"))["chosen"]
out_fn = Z6 + "results/baseline_40.json"
done = {}
if os.path.exists(out_fn):
    for row in json.load(open(out_fn)):
        done[row["name"]] = row

results = list(done.values())
nA = len(AFR_SUB)

for idx_w, w in enumerate(bw):
    nm = w["name"]; ch = w["ch"]; b38 = int(w["b38"]); e38 = b38 + WIN_LEN
    if nm in done:
        print(f"[{idx_w+1:2d}/40] {nm} already done", flush=True)
        continue
    t0 = time.time()
    try:
        s19, e19, bb = Yl.hg19_span(ch, b38, e38)
        # Verify 1-to-1 single chain block length match
        if len(bb) != 1 or abs((e19 - s19) - WIN_LEN) > 50:
            print(f"[{idx_w+1:2d}/40] SKIP {nm}: chain len mismatch ({len(bb)}, {e19-s19})", flush=True)
            continue
        delta = b38 - s19
        h_arr, c_arr, anc, conf = get_ancestral(ch, b38, e38, nm)
        d_gt, d_ref, d_alt, d_gq = get_arch("den", ch, s19, e19, nm)
        v_gt, v_ref, v_alt, v_gq = get_arch("vin", ch, s19, e19, nm)
        poly = get_gnomad_afr_freqs(ch, b38, e38, nm)

        # Human-chimp calibration (exact Stage Z4 method)
        ok_hc = (h_arr > 0) & (c_arr > 0)
        d_hc = float((h_arr[ok_hc] != c_arr[ok_hc]).mean()) if ok_hc.sum() > 500 else np.nan
        hc_fac = d_hc / 0.0123 if np.isfinite(d_hc) and d_hc > 0 else np.nan

        L_call = 0
        s_AA = 0.0; s_ADen = 0.0; s_AVin = 0.0; s_DenVin = 0.0
        L_span = min(WIN_LEN + 1, len(d_gt), len(v_gt), len(anc))
        for off in range(L_span):
            if conf[off] < 2: continue
            hr = int(h_arr[off]); dr = int(d_ref[off]); vr = int(v_ref[off])
            if hr == 0 or dr == 0 or vr == 0 or hr != dr or vr != dr: continue
            if d_gt[off] < 0 or d_gq[off] < 30 or v_gt[off] < 0 or v_gq[off] < 30: continue
            alt_set = set()
            has_g = off in poly
            if has_g:
                gr, ga, pa = poly[off]
                if gr != dr: continue
                alt_set.add(ga)
            else:
                pa = 0.0
            if d_gt[off] > 0: alt_set.add(int(d_alt[off]))
            if v_gt[off] > 0: alt_set.add(int(v_alt[off]))
            if len(alt_set) > 1: continue
            L_call += 1
            if len(alt_set) == 0: continue
            gd = float(d_gt[off]) / 2.0
            gv = float(v_gt[off]) / 2.0
            s_AA += 2.0 * pa * (1.0 - pa) * (nA / (nA - 1))
            s_ADen += pa * (1.0 - gd) + (1.0 - pa) * gd
            s_AVin += pa * (1.0 - gv) + (1.0 - pa) * gv
            s_DenVin += gd * (1.0 - gv) + (1.0 - gd) * gv

        if L_call < 2000 or not np.isfinite(hc_fac):
            print(f"[{idx_w+1:2d}/40] LOWCALL {nm}: L_call={L_call}, hc_fac={hc_fac}", flush=True)
            continue

        def t_ka(diffs, fossil_sum_ka, cal=False):
            d = diffs / L_call
            if cal: d = d / hc_fac
            return round((d / (2.0 * MU_MAIN) + 0.5 * fossil_sum_ka * 1e3) / 1e3, 1)

        row = {
            "name": nm, "ch": ch, "b38": b38, "e38": e38, "s19": s19, "e19": e19,
            "L_call": L_call, "d_hc": round(d_hc, 5), "hc_fac": round(hc_fac, 4),
            "per10kb_AA": round(1e4 * s_AA / L_call, 2),
            "per10kb_ADen": round(1e4 * s_ADen / L_call, 2),
            "per10kb_AVin": round(1e4 * s_AVin / L_call, 2),
            "per10kb_DenVin": round(1e4 * s_DenVin / L_call, 2),
            "t_AA_uncal": t_ka(s_AA, 0.0, False),
            "t_ADen_uncal": t_ka(s_ADen, T_DEN_KA, False),
            "t_AVin_uncal": t_ka(s_AVin, T_VIN_KA, False),
            "t_DenVin_uncal": t_ka(s_DenVin, T_DEN_KA + T_VIN_KA, False),
            "t_AA_cal": t_ka(s_AA, 0.0, True),
            "t_ADen_cal": t_ka(s_ADen, T_DEN_KA, True),
            "t_AVin_cal": t_ka(s_AVin, T_VIN_KA, True),
            "t_DenVin_cal": t_ka(s_DenVin, T_DEN_KA + T_VIN_KA, True),
        }
        results.append(row)
        json.dump(results, open(out_fn, "w"), indent=2)
        print(f"[{idx_w+1:2d}/40] {nm:20s} L={L_call:5d} hc={hc_fac:.2f} | AA={row['t_AA_cal']:6.0f}k ADen={row['t_ADen_cal']:6.0f}k AVin={row['t_AVin_cal']:6.0f}k DenVin={row['t_DenVin_cal']:6.0f}k | {L.used()/1e6:5.1f}MB ({time.time()-t0:.1f}s)", flush=True)
    except Exception as ex:
        print(f"[{idx_w+1:2d}/40] ERR {nm}: {ex}", flush=True)

# Print summary distribution!
print(f"\n=== BASELINE SUMMARY (N={len(results)} random 34.3-kb windows, total downloaded={L.used()/1e6:.2f} MB) ===")
for col in ("t_AA_cal", "t_ADen_cal", "t_AVin_cal", "t_DenVin_cal", "t_ADen_uncal", "t_AVin_uncal"):
    vals = np.array([r[col] for r in results])
    print(f"  {col:14s}: median={np.median(vals):6.0f}k  mean={vals.mean():6.0f}k  IQR=[{np.percentile(vals,25):6.0f}k, {np.percentile(vals,75):6.0f}k]  p90={np.percentile(vals,90):6.0f}k  p95={np.percentile(vals,95):6.0f}k  max={vals.max():6.0f}k  frac>=1500k={(vals>=1500).mean()*100:4.1f}%  frac>=3000k={(vals>=3000).mean()*100:4.1f}%")
