# Stage Z9 Check 1: Extend Stage Z6 random baseline from 39 to ~360 random 34.3-kb autosomal windows.
# Excludes UCSC hg38 segmental duplications and assembly gaps. Uses <=2 workers, <4 GB RAM.
# UNTESTED HYPOTHESIS WORK. Open data only, free local Python.
import os, sys, json, time, gzip, urllib.request, urllib.error, multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np, pysam
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ.setdefault("CURL_CA_BUNDLE", "/etc/ssl/certs/ca-certificates.crt")

sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z9 = "/workspace/ghost-dna/followup/stageZ9/"
Z6 = "/workspace/ghost-dna/followup/stageZ6/"
SC = Z9 + "scratch/"
LOG = Z9 + "bytes_Z9.log"
OUT_JSONL = Z9 + "results/baseline_360.jsonl"
PLAN_FN = Z9 + "results/baseline_plan.json"
os.makedirs(SC + "idx", exist_ok=True)
os.makedirs(Z9 + "results", exist_ok=True)

L = Yl.L; Yl.Y = Z9; Yl.SC = SC; L.LOG = LOG; L.LIMIT = 4_500_000_000
BR = Yl.BR
chain_dst = SC + "chain.gz"
if not os.path.exists(chain_dst):
    os.symlink("/workspace/ghost-dna/followup/stageX/scratch/chain.gz", chain_dst)

MU_MAIN = 0.5e-9
T_DEN_KA = 65.0
T_VIN_KA = 52.0
WIN_LEN = 34260
VALID = {ord(x) for x in "ACGT"}

AFR_FULL_IDX = Dt.hid[Dt.AFRICANS]
rng_sub = np.random.default_rng(42)
AFR_SUB = np.sort(rng_sub.choice(AFR_FULL_IDX, 200, replace=False))
S_IDX = AFR_SUB // 2
A_IDX = AFR_SUB % 2

def log_bytes(n, tag, src="ensembl"):
    with open(LOG, "a") as f:
        f.write(f"{n}\t{tag}\t{src}\n")

def download_ucsc(url, dst, tag):
    if not os.path.exists(dst):
        req = urllib.request.Request(url, headers={"User-Agent": "GhostDNA-research/1.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            raw = resp.read()
        open(dst, "wb").write(raw)
        log_bytes(len(raw), tag, "ucsc")
    return dst

def load_intervals(fn, ch_col, s_col, e_col):
    iv = {}
    with gzip.open(fn, "rt") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) <= max(ch_col, s_col, e_col): continue
            c = t[ch_col]
            if not c.startswith("chr"): continue
            cnum = c[3:]
            if cnum not in {str(i) for i in range(1, 23)}: continue
            iv.setdefault(cnum, []).append((int(t[s_col]), int(t[e_col])))
    # merge intervals per chr
    out = {}
    for c, arr in iv.items():
        arr.sort()
        m = []
        for s, e in arr:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e))
            else:
                m.append((s, e))
        out[c] = np.array(m, dtype=np.int64)
    return out

def overlaps(iv_map, ch, b, e):
    arr = iv_map.get(ch)
    if arr is None or len(arr) == 0: return False
    idx = np.searchsorted(arr[:, 0], e, side="left")
    if idx > 0 and arr[idx - 1, 1] > b:
        return True
    return False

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
            log_bytes(len(raw), tag, "ensembl")
            return json.loads(raw)
        except urllib.error.HTTPError as err:
            if err.code == 500 and (e - b) > 5000:
                out = []
                cur = b
                while cur <= e:
                    ce = min(e, cur + 4999)
                    try: out.extend(fetch_epo_chunk(ch, cur, ce, f"{tag}_{cur}"))
                    except Exception: pass
                    cur = ce + 1
                    time.sleep(0.15)
                return out
            if err.code == 429:
                time.sleep(3 * (attempt + 1)); continue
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
            ha = alns.get("homo_sapiens")
            if not ha: continue
            hseq = ha["seq"].upper()
            cseq = alns["pan_troglodytes"]["seq"].upper() if "pan_troglodytes" in alns else ""
            gseq = alns["gorilla_gorilla"]["seq"].upper() if "gorilla_gorilla" in alns else ""
            oseq = alns["pongo_abelii"]["seq"].upper() if "pongo_abelii" in alns else ""
            pos = int(ha["start"])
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
        try: a1, a2 = [als[int(x)] for x in gstr.replace("|", "/").split("/")]
        except Exception: continue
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

def get_gnomad_afr(ch, b38, e38, nm):
    h, rid = Yl.hdr(ch); ix = Yl.csi(ch)
    tmp = SC + f"tmp_{nm}_{os.getpid()}.bcf"
    BR.fetch(Yl.GN % ch, ix, rid, b38, e38, h, tmp, f"gn_{nm}")
    vf = pysam.VariantFile(tmp)
    poly = {}  # off -> (r_ord, a_ord, pa, hap_vec_uint8)
    for rec in vf:
        if rec.pos < b38 or rec.pos > e38: continue
        if len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        r_ord = ord(rec.ref.upper()); a_ord = ord(rec.alts[0].upper())
        if r_ord not in VALID or a_ord not in VALID: continue
        gts = [s["GT"] for s in rec.samples.values()]
        vals = np.empty(len(S_IDX), dtype=np.uint8)
        ok = True
        for i, (si, ai) in enumerate(zip(S_IDX, A_IDX)):
            g = gts[si]
            if g is None or g[ai] is None or g[ai] < 0 or g[ai] > 1:
                ok = False; break
            vals[i] = g[ai]
        if not ok: continue
        poly[int(rec.pos) - b38] = (r_ord, a_ord, float(vals.mean()), vals)
    vf.close()
    if os.path.exists(tmp): os.remove(tmp)
    return poly

def process_window(w):
    nm = w["name"]; ch = w["ch"]; b38 = int(w["b38"]); e38 = b38 + WIN_LEN
    t0 = time.time()
    s19, e19, bb = Yl.hg19_span(ch, b38, e38)
    if len(bb) != 1 or abs((e19 - s19) - WIN_LEN) > 50:
        return {"name": nm, "status": "skip_chain"}
    h_arr, c_arr, anc, conf = get_ancestral(ch, b38, e38, nm)
    d_gt, d_ref, d_alt, d_gq = get_arch("den", ch, s19, e19, nm)
    v_gt, v_ref, v_alt, v_gq = get_arch("vin", ch, s19, e19, nm)
    poly = get_gnomad_afr(ch, b38, e38, nm)

    ok_hc = (h_arr > 0) & (c_arr > 0)
    d_hc = float((h_arr[ok_hc] != c_arr[ok_hc]).mean()) if ok_hc.sum() > 500 else np.nan
    hc_fac = d_hc / 0.0123 if np.isfinite(d_hc) and d_hc > 0 else np.nan

    L_call = 0
    s_AA = s_ADen = s_AVin = s_DenVin = 0.0
    nA = len(AFR_SUB)
    hap_rows = []
    L_span = min(WIN_LEN + 1, len(d_gt), len(v_gt), len(anc))
    for off in range(L_span):
        if conf[off] < 2: continue
        hr = int(h_arr[off]); dr = int(d_ref[off]); vr = int(v_ref[off])
        if hr == 0 or dr == 0 or vr == 0 or hr != dr or vr != dr: continue
        if d_gt[off] < 0 or d_gq[off] < 30 or v_gt[off] < 0 or v_gq[off] < 30: continue
        alt_set = set()
        has_g = off in poly
        if has_g:
            gr, ga, pa, hv = poly[off]
            if gr != dr: continue
            alt_set.add(ga)
        else:
            pa = 0.0; hv = None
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
        if hv is not None and 0.0 < pa < 1.0:
            hap_rows.append(hv)

    if L_call < 2000 or not np.isfinite(hc_fac):
        return {"name": nm, "status": "lowcall", "L_call": L_call}

    def t_ka(diffs, fossil_sum_ka, cal=False):
        d = diffs / L_call
        if cal: d = d / hc_fac
        return round((d / (2.0 * MU_MAIN) + 0.5 * fossil_sum_ka * 1e3) / 1e3, 1)

    # Pairwise within-Africa divergence & distinct 2-group split
    t_aa_p95 = t_aa_p99 = t_aa_max = t_aa_2grp = 0.0
    grp_minor_frac = 0.0
    if len(hap_rows) > 0:
        H = np.array(hap_rows, dtype=np.float32)  # (M, 200)
        # Pairwise Hamming distance matrix (200 x 200)
        pw = H.T @ (1.0 - H) + (1.0 - H).T @ H
        triu = pw[np.triu_indices(nA, k=1)]
        t_aa_p95 = t_ka(float(np.percentile(triu, 95)), 0.0, True)
        t_aa_p99 = t_ka(float(np.percentile(triu, 99)), 0.0, True)
        t_aa_max = t_ka(float(triu.max()), 0.0, True)
        # 2-cluster split (average linkage) to capture distinct African DNA groups
        if triu.max() > 0:
            Z = linkage(squareform(pw, checks=False), method="average")
            # Try cutting into k=2..6 clusters and take the deepest pair of clusters each with >=10 haps (5%)
            best_between = 0.0
            best_frac = 0.0
            for k in (2, 3, 4, 5):
                lab = fcluster(Z, k, criterion="maxclust")
                big = [c for c in np.unique(lab) if (lab == c).sum() >= 10]
                if len(big) >= 2:
                    for i in range(len(big)):
                        for j in range(i + 1, len(big)):
                            m1 = (lab == big[i]); m2 = (lab == big[j])
                            mean_d = float(pw[np.ix_(m1, m2)].mean())
                            if mean_d > best_between:
                                best_between = mean_d
                                best_frac = min(int(m1.sum()), int(m2.sum())) / nA
            t_aa_2grp = t_ka(best_between, 0.0, True)
            grp_minor_frac = round(best_frac, 3)

    return {
        "status": "ok", "source": w.get("source", "z9_new"),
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
        "t_AA_p95_cal": t_aa_p95,
        "t_AA_p99_cal": t_aa_p99,
        "t_AA_max_cal": t_aa_max,
        "t_AA_2grp_cal": t_aa_2grp,
        "grp_minor_frac": grp_minor_frac,
        "sec": round(time.time() - t0, 1),
    }

def main():
    # 1) Download UCSC hg38 SegDup and Gap tracks
    sd_fn = download_ucsc("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz", SC + "genomicSuperDups.txt.gz", "ucsc_segdup_hg38")
    gap_fn = download_ucsc("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/gap.txt.gz", SC + "gap.txt.gz", "ucsc_gap_hg38")
    segdups = load_intervals(sd_fn, 1, 2, 3)
    gaps = load_intervals(gap_fn, 1, 2, 3)

    # 2) Load existing 39 Z6 windows and check if any overlap segdup/gap
    z6_rows = json.load(open(Z6 + "results/baseline_40.json"))
    z6_clean = []
    z6_sd = 0
    for r in z6_rows:
        ov_sd = overlaps(segdups, r["ch"], r["b38"], r["e38"])
        ov_gp = overlaps(gaps, r["ch"], r["b38"], r["e38"])
        if ov_sd or ov_gp: z6_sd += 1
        r["overlaps_segdup"] = ov_sd; r["overlaps_gap"] = ov_gp
        z6_clean.append(r)
    print(f"Existing Z6 baseline: {len(z6_rows)} windows ({z6_sd} overlap segdup/gap)", flush=True)

    # 3) Plan 330 new non-overlapping random autosomal 34.3-kb windows (total ~360 after lowcall attrition)
    if os.path.exists(PLAN_FN):
        plan = json.load(open(PLAN_FN))
    else:
        size = {}
        for l in gzip.open(chain_dst, "rt"):
            if l.startswith("chain"):
                t = l.split(); size[t[7]] = int(t[8])
        auto = [f"chr{i}" for i in range(1, 23)]
        tot = sum(size[c] for c in auto)
        rng = np.random.default_rng(20261218)
        existing = [(r["ch"], int(r["b38"]), int(r["e38"])) for r in z6_rows]
        chosen = []
        tries = 0
        while len(chosen) < 330 and tries < 20000:
            tries += 1
            x = int(rng.integers(0, tot))
            ch = None
            for c in auto:
                if x < size[c]: ch = c[3:]; b = x; break
                x -= size[c]
            e = b + WIN_LEN
            if b < 3_000_000 or e > size["chr" + ch] - 3_000_000: continue
            if ch == "10" and b < 65_700_000 and e > 63_600_000: continue  # exclude chr10 D +-1 Mb
            if overlaps(gaps, ch, b, e) or overlaps(segdups, ch, b, e): continue
            if any(ch == c and b < e2 + 50_000 and e > b2 - 50_000 for c, b2, e2 in existing): continue
            if any(ch == c and b < e2 + 50_000 and e > b2 - 50_000 for c, b2, e2 in chosen): continue
            try:
                s19, e19, bb = Yl.hg19_span(ch, b, e)
            except Exception:
                continue
            if len(bb) != 1 or abs((e19 - s19) - WIN_LEN) > 50: continue
            chosen.append((ch, b, e))
        # Also include the clean Z6 windows (without segdup/gap) if we want uniform t_AA_2grp_cal,
        # OR we can reuse Z6's 39 exact metrics and run 330 new windows (so 330+ new have t_AA_2grp_cal AND all ~360 have Z6's exact metrics!)
        plan = [{"name": f"z9_chr{ch}_{b}", "ch": ch, "b38": b, "e38": e, "source": "z9_new"} for ch, b, e in chosen]
        json.dump(plan, open(PLAN_FN, "w"), indent=2)
        print(f"Planned {len(plan)} new clean random 34.3-kb windows (tries={tries})", flush=True)

    # 4) Pre-cache all 22 chromosome indexes sequentially before spawning 2 workers
    chs_needed = sorted({w["ch"] for w in plan}, key=lambda x: int(x))
    print(f"Pre-caching indexes for {len(chs_needed)} chromosomes...", flush=True)
    for ch in chs_needed:
        Yl.hdr(ch); Yl.csi(ch); Yl.tbi("den", ch); Yl.tbi("vin", ch)
    print(f"Indexes cached. Total bytes so far: {L.used()/1e6:.1f} MB", flush=True)

    # 5) Resume support
    done = set()
    if os.path.exists(OUT_JSONL):
        for line in open(OUT_JSONL):
            if line.strip():
                r = json.loads(line)
                done.add(r["name"])
    todo = [w for w in plan if w["name"] not in done]
    print(f"Already done: {len(done)}, remaining: {len(todo)}. Running with 2 workers...", flush=True)

    n_ok = n_skip = n_err = 0
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(process_window, w): w for w in todo}
        for k, fut in enumerate(as_completed(futs), 1):
            w = futs[fut]
            try:
                res = fut.result()
            except Exception as exc:
                res = {"name": w["name"], "status": "err", "err": str(exc)[:200]}
            with open(OUT_JSONL, "a") as outf:
                outf.write(json.dumps(res) + "\n")
            if res.get("status") == "ok":
                n_ok += 1
                if n_ok % 10 == 0 or n_ok <= 5 or res["t_ADen_cal"] >= 3500 or res["t_DenVin_cal"] >= 3500 or res["t_AA_2grp_cal"] >= 3500:
                    print(f"[{k:3d}/{len(todo)}] {res['name']:20s} L={res['L_call']:5d} hc={res['hc_fac']:.2f} | AA={res['t_AA_cal']:5.0f}k 2grp={res['t_AA_2grp_cal']:5.0f}k ADen={res['t_ADen_cal']:5.0f}k DenVin={res['t_DenVin_cal']:5.0f}k ({res['sec']}s)", flush=True)
            elif res.get("status") == "err":
                n_err += 1
                print(f"[{k:3d}/{len(todo)}] ERR {w['name']}: {res.get('err')}", flush=True)
            else:
                n_skip += 1
    print(f"DONE: ok={n_ok}, skip={n_skip}, err={n_err}, total_bytes={L.used()/1e6:.1f} MB", flush=True)

if __name__ == "__main__":
    main()
