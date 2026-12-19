# Stage Z8 Step 2: Exact Stage Z6 callable-bp molecular clock + archaic matching + shared new mutations
# + comparison against the 39 random windows from Stage Z6 (baseline_40.json).
# UNTESTED HYPOTHESIS WORK. Open data only, free local Python (<= 2 threads).
import os, sys, json, time, urllib.request, urllib.error, numpy as np
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z8 = "/workspace/ghost-dna/followup/stageZ8/"
LOG = Z8 + "bytes_Z8.log"
CAP = 2_500_000_000
SC = Z8 + "scratch/"
L = Yl.L; Yl.Y = Z8; Yl.SC = SC; L.LOG = LOG; L.LIMIT = CAP
Yl.ARCH["alt"] = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz"

MU_MAIN = 0.5e-9
FOSSIL = {"Blk": 0.0, "OrdA": 0.0, "OrdO": 0.0, "Den": 65.0, "Vin": 52.0, "Alt": 122.0}
VALID = {ord(x) for x in "ACGT"}

# Load 39-window random baseline from Stage Z6
b40 = json.load(open("/workspace/ghost-dna/followup/stageZ6/results/baseline_40.json"))
B_AA = np.array([r["t_AA_cal"] for r in b40])
B_ADEN = np.array([r["t_ADen_cal"] for r in b40])
B_AVIN = np.array([r["t_AVin_cal"] for r in b40])
B_DENVIN = np.array([r["t_DenVin_cal"] for r in b40])
N_B = len(b40)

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
                out = []; cur = b
                while cur <= e:
                    ce = min(e, cur + 4999)
                    try: out.extend(fetch_epo_chunk(ch, cur, ce, f"{tag}_{cur}"))
                    except Exception: pass
                    cur = ce + 1; time.sleep(0.15)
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
        cur = ce + 1; time.sleep(0.15)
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

def lift_pos38_to_19(pos38, bb):
    # bb rows: (t_start_hg19, q_start_hg38, size)
    for t0, q0, sz in bb:
        if q0 <= pos38 < q0 + sz:
            return int(t0 + (pos38 - q0))
    return -1

scan = json.load(open(Z8 + "results/scan_summary.json"))
results = []

for row in scan:
    cid = row["id"]
    if row.get("status") != "ok":
        results.append(row); continue
    t0 = time.time()
    ch = row["ch"]; b38 = int(row["eval_b38"]); e38 = int(row["eval_e38"])
    s19, e19, bb = Yl.hg19_span(ch, b38, e38)
    sl = np.load(Z8 + f"results/slice_{cid}.npz", allow_pickle=True)
    pos_b = sl["pos"]; refs_b = sl["refs"]; alts_b = sl["alts"]
    nhap = int(sl["nhap"])
    H_b = np.unpackbits(sl["H"], axis=1)[:, :nhap]
    mem_mask = sl["mem_mask"]

    # Define groups in hid-space:
    # Blk = African carriers of the block (or all carriers if needed, but specifically African carriers)
    blk_afr = np.where(mem_mask & Dt.AFRICANS)[0]
    ord_afr = np.where((~mem_mask) & Dt.AFRICANS)[0]
    ord_ooa = np.where((~mem_mask) & Dt.G["OutOfAfrica"])[0]
    if len(blk_afr) < 4:
        blk_afr = np.where(mem_mask)[0]
    nB = len(blk_afr); nOA = len(ord_afr); nOO = len(ord_ooa)

    # Precompute frequencies at polymorphic sites
    poly = {}
    for k, p38 in enumerate(pos_b):
        p38 = int(p38)
        if b38 <= p38 <= e38:
            pb = float(H_b[k, blk_afr].mean())
            poa = float(H_b[k, ord_afr].mean()) if nOA > 0 else 0.0
            poo = float(H_b[k, ord_ooa].mean()) if nOO > 0 else 0.0
            poly[p38] = (ord(str(refs_b[k])), ord(str(alts_b[k])), pb, poa, poo)

    # Fetch ancestral EPO + 3 archaic VCFs
    h_arr, c_arr, anc, conf = get_ancestral(ch, b38, e38, cid)
    d_gt, d_ref, d_alt, d_gq = get_arch("den", ch, s19, e19, cid)
    v_gt, v_ref, v_alt, v_gq = get_arch("vin", ch, s19, e19, cid)
    a_gt, a_ref, a_alt, a_gq = get_arch("alt", ch, s19, e19, cid)

    ok_hc = (h_arr > 0) & (c_arr > 0)
    d_hc = float((h_arr[ok_hc] != c_arr[ok_hc]).mean()) if ok_hc.sum() > 500 else np.nan
    hc_fac = d_hc / 0.0123 if np.isfinite(d_hc) and d_hc > 0 else np.nan

    L_call = 0
    sums = {k: 0.0 for k in ("B_B", "OA_OA", "B_OA", "B_Den", "B_Vin", "B_Alt", "OA_Den", "OA_Vin", "OA_Alt", "Den_Vin", "Den_Alt", "Vin_Alt")}
    der = {
        "sh_Blk_Den_not_Ord": 0,
        "sh_Blk_Vin_not_Ord": 0,
        "sh_Blk_Alt_not_Ord": 0,
        "sh_Blk_AnyNea_not_Ord": 0,
        "sh_Blk_Den_AnyNea_not_Ord": 0,
        "sh_Blk_Den_only_not_Ord_Nea": 0,
        "sh_Blk_Nea_only_not_Ord_Den": 0,
        "priv_Blk_not_Ord_Arch": 0,
        "sh_Ord_AnyNea_not_Blk": 0,
        "sh_Ord_Den_not_Blk": 0,
        "priv_Ord_not_Blk_Arch": 0,
    }
    diag_hg19 = []

    for off38 in range(e38 - b38 + 1):
        p38 = b38 + off38
        p19 = lift_pos38_to_19(p38, bb)
        if p19 < s19 or p19 > e19: continue
        off19 = p19 - s19
        if conf[off38] < 2: continue
        hr = int(h_arr[off38]); dr = int(d_ref[off19]); vr = int(v_ref[off19]); ar = int(a_ref[off19])
        if hr == 0 or dr == 0 or vr == 0 or ar == 0: continue
        if not (hr == dr == vr == ar): continue
        if d_gt[off19] < 0 or d_gq[off19] < 30: continue
        if v_gt[off19] < 0 or v_gq[off19] < 30: continue
        if a_gt[off19] < 0 or a_gq[off19] < 30: continue

        alt_set = set()
        if p38 in poly:
            gr, ga, pb, poa, poo = poly[p38]
            if gr != dr: continue
            alt_set.add(ga)
        else:
            pb = poa = poo = 0.0
            ga = 0
        if d_gt[off19] > 0: alt_set.add(int(d_alt[off19]))
        if v_gt[off19] > 0: alt_set.add(int(v_alt[off19]))
        if a_gt[off19] > 0: alt_set.add(int(a_alt[off19]))
        if len(alt_set) > 1: continue

        L_call += 1
        if len(alt_set) == 0: continue
        alt_base = next(iter(alt_set))
        gd = float(d_gt[off19]) / 2.0
        gv = float(v_gt[off19]) / 2.0
        ga_alt = float(a_gt[off19]) / 2.0

        sums["B_B"] += 2.0 * pb * (1.0 - pb) * (nB / max(nB - 1, 1))
        sums["OA_OA"] += 2.0 * poa * (1.0 - poa) * (nOA / max(nOA - 1, 1))
        sums["B_OA"] += pb * (1.0 - poa) + (1.0 - pb) * poa
        sums["B_Den"] += pb * (1.0 - gd) + (1.0 - pb) * gd
        sums["B_Vin"] += pb * (1.0 - gv) + (1.0 - pb) * gv
        sums["B_Alt"] += pb * (1.0 - ga_alt) + (1.0 - pb) * ga_alt
        sums["OA_Den"] += poa * (1.0 - gd) + (1.0 - poa) * gd
        sums["OA_Vin"] += poa * (1.0 - gv) + (1.0 - poa) * gv
        sums["OA_Alt"] += poa * (1.0 - ga_alt) + (1.0 - poa) * ga_alt
        sums["Den_Vin"] += gd * (1.0 - gv) + (1.0 - gd) * gv
        sums["Den_Alt"] += gd * (1.0 - ga_alt) + (1.0 - gd) * ga_alt
        sums["Vin_Alt"] += gv * (1.0 - ga_alt) + (1.0 - gv) * ga_alt

        # Derived (new mutation) allele frequencies relative to EPO ancestral base
        anc_b = int(anc[off38])
        if anc_b == dr:
            db, doa, dd, dv, da = pb, poa, gd, gv, ga_alt
        elif anc_b == alt_base:
            db, doa, dd, dv, da = 1.0 - pb, 1.0 - poa, 1.0 - gd, 1.0 - gv, 1.0 - ga_alt
        else:
            continue

        b_hi = (db >= 0.8); o_lo = (doa <= 0.1)
        o_hi = (doa >= 0.8); b_lo = (db <= 0.1)
        den_has = (dd >= 0.5); vin_has = (dv >= 0.5); alt_has = (da >= 0.5)
        any_nea = vin_has or alt_has

        if b_hi and o_lo:
            if den_has: der["sh_Blk_Den_not_Ord"] += 1
            if vin_has: der["sh_Blk_Vin_not_Ord"] += 1
            if alt_has: der["sh_Blk_Alt_not_Ord"] += 1
            if any_nea: der["sh_Blk_AnyNea_not_Ord"] += 1
            if den_has and any_nea: der["sh_Blk_Den_AnyNea_not_Ord"] += 1
            if den_has and not any_nea: der["sh_Blk_Den_only_not_Ord_Nea"] += 1
            if any_nea and not den_has: der["sh_Blk_Nea_only_not_Ord_Den"] += 1
            if not den_has and not any_nea: der["priv_Blk_not_Ord_Arch"] += 1
        elif o_hi and b_lo:
            if any_nea: der["sh_Ord_AnyNea_not_Blk"] += 1
            if den_has: der["sh_Ord_Den_not_Blk"] += 1
            if not den_has and not any_nea: der["priv_Ord_not_Blk_Arch"] += 1

    # Also save all diagnostic sites (hg19) for Ballito Bay A check (don't restrict to archaic callable)
    for k, p38 in enumerate(pos_b):
        p38 = int(p38)
        if not (b38 <= p38 <= e38): continue
        pb = float(H_b[k, blk_afr].mean())
        poa = float(H_b[k, ord_afr].mean()) if nOA > 0 else 0.0
        if (pb >= 0.8 and poa <= 0.1) or (pb <= 0.2 and poa >= 0.9):
            p19 = lift_pos38_to_19(p38, bb)
            if p19 > 0:
                blk_base = str(alts_b[k]) if pb >= 0.8 else str(refs_b[k])
                ord_base = str(refs_b[k]) if pb >= 0.8 else str(alts_b[k])
                diag_hg19.append({"hg19": p19, "hg38": p38, "blk_base": blk_base, "ord_base": ord_base})
    json.dump(diag_hg19, open(Z8 + f"results/diag_{cid}.json", "w"))

    def t_ka(diffs, fossil_sum_ka, cal=False):
        if L_call == 0: return None
        d = diffs / L_call
        if cal:
            if not np.isfinite(hc_fac): return None
            d = d / hc_fac
        return round((d / (2.0 * MU_MAIN) + 0.5 * fossil_sum_ka * 1e3) / 1e3, 1)

    ages_uncal = {
        "B_B": t_ka(sums["B_B"], 0.0, False),
        "OA_OA": t_ka(sums["OA_OA"], 0.0, False),
        "B_OA": t_ka(sums["B_OA"], 0.0, False),
        "B_Den": t_ka(sums["B_Den"], FOSSIL["Den"], False),
        "B_Vin": t_ka(sums["B_Vin"], FOSSIL["Vin"], False),
        "B_Alt": t_ka(sums["B_Alt"], FOSSIL["Alt"], False),
        "OA_Den": t_ka(sums["OA_Den"], FOSSIL["Den"], False),
        "OA_Vin": t_ka(sums["OA_Vin"], FOSSIL["Vin"], False),
        "OA_Alt": t_ka(sums["OA_Alt"], FOSSIL["Alt"], False),
        "Den_Vin": t_ka(sums["Den_Vin"], FOSSIL["Den"] + FOSSIL["Vin"], False),
    }
    ages_cal = {
        "B_B": t_ka(sums["B_B"], 0.0, True),
        "OA_OA": t_ka(sums["OA_OA"], 0.0, True),
        "B_OA": t_ka(sums["B_OA"], 0.0, True),
        "B_Den": t_ka(sums["B_Den"], FOSSIL["Den"], True),
        "B_Vin": t_ka(sums["B_Vin"], FOSSIL["Vin"], True),
        "B_Alt": t_ka(sums["B_Alt"], FOSSIL["Alt"], True),
        "OA_Den": t_ka(sums["OA_Den"], FOSSIL["Den"], True),
        "OA_Vin": t_ka(sums["OA_Vin"], FOSSIL["Vin"], True),
        "OA_Alt": t_ka(sums["OA_Alt"], FOSSIL["Alt"], True),
        "Den_Vin": t_ka(sums["Den_Vin"], FOSSIL["Den"] + FOSSIL["Vin"], True),
    }
    per10kb = {k: round(1e4 * v / max(L_call, 1), 2) for k, v in sums.items()}

    # Closest archaic to Block
    arch_dists = [("Denisovan", ages_cal["B_Den"]), ("Vindija Neand.", ages_cal["B_Vin"]), ("Altai Neand.", ages_cal["B_Alt"])]
    valid_arch = [(a, v) for a, v in arch_dists if v is not None]
    closest_arch = min(valid_arch, key=lambda x: x[1])[0] if valid_arch else "NA"

    # Rank vs 39 random windows (how many of 39 random windows are strictly smaller)
    rank_B_OA_vs_AA = int((B_AA < ages_cal["B_OA"]).sum()) if ages_cal["B_OA"] is not None else None
    rank_OA_Den = int((B_ADEN < ages_cal["OA_Den"]).sum()) if ages_cal["OA_Den"] is not None else None
    rank_B_Den = int((B_ADEN < ages_cal["B_Den"]).sum()) if ages_cal["B_Den"] is not None else None
    rank_Den_Vin = int((B_DENVIN < ages_cal["Den_Vin"]).sum()) if ages_cal["Den_Vin"] is not None else None

    # Verdict: does it look like chr10 block D?
    # chr10 D signature: Africa-only/enriched + B_Den << B_Vin/B_Alt + B_Den << B_OA + sh_Blk_Den_only >> 0 + deep B_OA (>= 2000 ka)
    b_den = ages_cal["B_Den"] or 99999
    b_vin = ages_cal["B_Vin"] or 99999
    b_oa = ages_cal["B_OA"] or 0
    is_den_like = (b_den < 0.7 * b_vin) and (b_den < 0.7 * b_oa) and (der["sh_Blk_Den_only_not_Ord_Nea"] >= 5)
    is_nea_like = (b_vin < 0.7 * b_den) and (b_vin < 0.7 * b_oa) and (der["sh_Blk_Nea_only_not_Ord_Den"] >= 5)
    if is_den_like and b_oa >= 2000 and row["ooa_f"] <= 0.01:
        verdict = "chr10-D-like (Africa-only Denisovan match)"
    elif is_den_like:
        verdict = "Denisovan-leaning (weaker/shared)"
    elif is_nea_like:
        verdict = "Neanderthal-leaning"
    elif b_oa >= 1500:
        verdict = "Deep branch (matches NEITHER archaic)"
    else:
        verdict = "Ordinary / shallow (no archaic match)"

    res = dict(row)
    res.update({
        "s19": s19, "e19": e19,
        "n_blk_afr": nB, "n_ord_afr": nOA,
        "L_call": L_call, "d_hc": round(d_hc, 5) if np.isfinite(d_hc) else None,
        "hc_fac": round(hc_fac, 4) if np.isfinite(hc_fac) else None,
        "per10kb": per10kb,
        "ages_uncal_ka": ages_uncal,
        "ages_cal_ka": ages_cal,
        "derived": der,
        "closest_arch": closest_arch,
        "rank_vs_39": {
            "B_OA_beats_AA": f"{rank_B_OA_vs_AA}/{N_B}",
            "OA_Den_beats": f"{rank_OA_Den}/{N_B}",
            "B_Den_beats": f"{rank_B_Den}/{N_B}",
            "Den_Vin_beats": f"{rank_Den_Vin}/{N_B}",
        },
        "n_diag_hg19": len(diag_hg19),
        "verdict": verdict,
    })
    results.append(res)
    json.dump(results, open(Z8 + "results/clock_summary.json", "w"), indent=2)
    print(f"[{cid:10s}] L={L_call:5d} hc={hc_fac:.2f} | B-OA={ages_cal['B_OA']:6.0f}k B-Den={ages_cal['B_Den']:6.0f}k B-Vin={ages_cal['B_Vin']:6.0f}k OA-Den={ages_cal['OA_Den']:6.0f}k | shDenOnly={der['sh_Blk_Den_only_not_Ord_Nea']:2d} shNeaOnly={der['sh_Blk_Nea_only_not_Ord_Den']:2d} privBlk={der['priv_Blk_not_Ord_Arch']:2d} | {verdict} ({time.time()-t0:.1f}s)", flush=True)

print(f"\nDONE Step 2. Total bytes downloaded: {L.used()} ({L.used()/1e6:.2f} MB)", flush=True)
