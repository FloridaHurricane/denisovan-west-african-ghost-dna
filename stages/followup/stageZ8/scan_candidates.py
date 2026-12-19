# Stage Z8 Step 1: Scan candidate regions in gnomAD HGDP+1KG phased BCFs
# to find the strongest Africa-enriched divergent block in each region.
# UNTESTED HYPOTHESIS WORK. Open data only, free local Python (<= 2 threads).
import os, sys, json, time, numpy as np, pysam
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z8 = "/workspace/ghost-dna/followup/stageZ8/"
LOG = Z8 + "bytes_Z8.log"
CAP = 2_500_000_000  # 2.5 GB hard cap (well under 3 GB)
SC = Z8 + "scratch/"
L = Yl.L; Yl.Y = Z8; Yl.SC = SC; L.LOG = LOG; L.LIMIT = CAP
BR = Yl.BR

# Candidate regions (GRCh38), verified from MyGene/Ensembl + primary papers
CANDIDATES = [
    {"id": "MUC7",      "group": "Positive control (Xu 2017)",            "ch": "4",  "b38": 70415000, "e38": 70500000, "gene_b38": 70430492, "gene_e38": 70482997},
    {"id": "NF1",       "group": "Durvasula 2020 (Table 1)",              "ch": "17", "b38": 31090000, "e38": 31390000, "gene_b38": 31094883, "gene_e38": 31382116},
    {"id": "HSD17B2",   "group": "Durvasula 2020 (Table 1)",              "ch": "16", "b38": 82000000, "e38": 82105000, "gene_b38": 82008119, "gene_e38": 82098534},
    {"id": "KCNIP4",    "group": "Durvasula 2020 (Table 1)",              "ch": "4",  "b38": 20725000, "e38": 21950000, "gene_b38": 20727542, "gene_e38": 21948772},
    {"id": "MTFR2",     "group": "Durvasula 2020 (Table 1, actual gene)", "ch": "6",  "b38": 136210000,"e38": 136270000,"gene_b38": 136231024,"gene_e38": 136250571},
    {"id": "MTBP",      "group": "AI-suggested (NOT in Durvasula 2020)",  "ch": "8",  "b38": 120440000,"e38": 120550000,"gene_b38": 120445390,"gene_e38": 120542133},
    {"id": "4qMB179",   "group": "Hammer 2011 (Table 1, 4q34.3)",         "ch": "4",  "b38": 178400000,"e38": 178480000,"gene_b38": 178421852,"gene_e38": 178461852},
    {"id": "HLA_A",     "group": "Confounder control (MHC/HLA)",          "ch": "6",  "b38": 29925000, "e38": 29975000, "gene_b38": 29941260, "gene_e38": 29949606},
    {"id": "HLA_B",     "group": "Confounder control (MHC/HLA)",          "ch": "6",  "b38": 31335000, "e38": 31385000, "gene_b38": 31353195, "gene_e38": 31367067},
    {"id": "APOL1",     "group": "Confounder control (selection)",        "ch": "22", "b38": 36235000, "e38": 36285000, "gene_b38": 36253071, "gene_e38": 36267530},
    {"id": "chr11_127", "group": "Non-archaic comparison (Stage Y2)",     "ch": "11", "b38": 127650000,"e38": 127691000,"gene_b38": 127650172,"gene_e38": 127690071},
]

VALID = {"A", "C", "G", "T"}
HID = Dt.hid
NHID = len(HID)
# Map full gnomAD sample/allele index for fast extraction
S_IDX = HID // 2
A_IDX = HID % 2

def fetch_gnomad_matrix(ch, b38, e38, tag):
    h, rid = Yl.hdr(ch); ix = Yl.csi(ch)
    tmp = SC + f"tmp_{tag}.bcf"
    BR.fetch(Yl.GN % ch, ix, rid, b38, e38, h, tmp, f"gn_{tag}")
    vf = pysam.VariantFile(tmp)
    pos_list, ref_list, alt_list, rows = [], [], [], []
    # Precompute sample indices needed
    u_samples = np.unique(S_IDX)
    for rec in vf:
        if rec.pos < b38 or rec.pos > e38: continue
        if len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        r, a = rec.ref.upper(), rec.alts[0].upper()
        if r not in VALID or a not in VALID: continue
        svals = list(rec.samples.values())
        row = np.empty(NHID, dtype=np.uint8)
        ok = True
        for k in range(NHID):
            g = svals[S_IDX[k]]["GT"]
            if g is None or g[A_IDX[k]] is None or g[A_IDX[k]] < 0 or g[A_IDX[k]] > 1:
                ok = False; break
            row[k] = g[A_IDX[k]]
        if not ok: continue
        pos_list.append(int(rec.pos))
        ref_list.append(r)
        alt_list.append(a)
        rows.append(row)
    vf.close()
    if os.path.exists(tmp): os.remove(tmp)
    if not rows:
        return np.array([], np.int64), [], [], np.zeros((0, NHID), np.uint8)
    return np.array(pos_list, np.int64), ref_list, alt_list, np.vstack(rows)

from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
def detect_hid(H_in, pos):
    cnt = H_in.sum(1); v = (cnt > 0) & (cnt < H_in.shape[1])
    H = H_in[v].astype(np.uint8); P = pos[v]; S = H.shape[0]
    if S < 50: return dict(S=int(S), L=0.0, clusters=[], H=H, pos=P)
    L = (P.max() - P.min()) / 1e3
    keys = [r.tobytes() for r in np.packbits(H.T, axis=1)]; uniq = {}; ui = []
    for i, k in enumerate(keys):
        if k not in uniq: uniq[k] = len(uniq); ui.append(i)
    inv = np.array([uniq[k] for k in keys]); U = H[:, ui].T.astype(np.float32)
    D = U @ (1 - U).T + (1 - U) @ U.T; np.fill_diagonal(D, 0)
    Zl = linkage(squareform(D.astype(np.float64), checks=False), "average"); cut = 0.0244 * S; cl = fcluster(Zl, cut, "distance")[inv]; del D
    rng = np.random.default_rng(1); out = []
    for c in np.unique(cl):
        m = np.where(cl == c)[0]
        if len(m) < 8: continue
        non = np.where(cl != c)[0]
        if len(non) < 20: continue
        sam = rng.choice(non, min(400, len(non)), replace=False); mem = rng.choice(m, min(100, len(m)), replace=False)
        Xm = H[:, mem].T.astype(np.float32); Xs = H[:, sam].T.astype(np.float32)
        dbet = float((Xm @ (1 - Xs).T + (1 - Xm) @ Xs.T).mean()); dnn = (Xs @ (1 - Xs).T + (1 - Xs) @ Xs.T); dwith = float(dnn.sum() / (len(sam) * (len(sam) - 1)))
        f = lambda g: [int((cl[Dt.G[g]] == c).sum()), int(Dt.G[g].sum())]
        row = dict(cluster=int(c), n=int(len(m)), ratio=dbet / max(dwith, 1e-6), d_between_per_kb=dbet / L, d_nonmember_per_kb=dwith / L, members=m, **{g: f(g) for g in ("PanAfrican", "AFR1KG", "SanMbuti", "OutOfAfrica", "EUR", "EAS", "SAS", "Papuan", "Bougainville", "MiddleEast", "AMR1KG", "HGDPOther")})
        fm = H[:, m].mean(1); fo = H[:, non].mean(1); dsites = np.where(((fm >= 0.8) & (fo <= 0.1)) | ((fm <= 0.2) & (fo >= 0.9)))[0]; p = P[dsites]; runs = []
        if len(p):
            s0 = prev = p[0]; c0 = 1; cur = [dsites[0]]
            for x, ix in zip(p[1:], dsites[1:]):
                if x - prev > 4000: runs.append((s0, prev, c0, cur)); s0 = x; c0 = 0; cur = []
                prev = x; c0 += 1; cur.append(ix)
            runs.append((s0, prev, c0, cur))
        if runs:
            r = max(runs, key=lambda r: r[2]); row.update(tract_kb=(r[1] - r[0]) / 1e3, tract_start=int(r[0]), tract_end=int(r[1]), n_diag_sites=int(r[2]))
        row["kind"] = Dt.kind(row); out.append(row)
    out.sort(key=lambda r: -r["ratio"])
    return dict(S=int(S), L=float(L), cut=float(cut), clusters=out, H=H, pos=P)

def scan_region(c):
    cid = c["id"]; ch = c["ch"]; b38 = c["b38"]; e38 = c["e38"]
    t0 = time.time()
    pos, refs, alts, H = fetch_gnomad_matrix(ch, b38, e38, cid)
    print(f"[{cid:10s}] chr{ch}:{b38}-{e38} ({(e38-b38)/1e3:.0f}kb): {len(pos)} biallelic SNVs, bytes={L.used()/1e6:.2f} MB ({time.time()-t0:.1f}s)", flush=True)
    if len(pos) < 30:
        return {"id": cid, "status": "too_few_snvs", "n_snvs": len(pos)}

    # Sliding 40-kb windows with 20-kb step (or single window if <= 55 kb)
    win_size = 40000
    step = 20000
    if e38 - b38 <= 55000:
        windows = [(b38, e38)]
    else:
        windows = []
        w0 = b38
        while w0 + win_size <= e38 + 5000:
            windows.append((w0, min(e38, w0 + win_size)))
            if w0 + win_size >= e38: break
            w0 += step

    best = None
    best_score = -1.0
    all_hits = []
    for (w0, w1) in windows:
        m = (pos >= w0) & (pos <= w1)
        if m.sum() < 40: continue
        Hw = H[m]; pw = pos[m]
        # Run exact Dt.detect logic on Hw (already in Dt.hid-space)
        res = detect_hid(Hw, pw)
        for cl in res["clusters"]:
            pan_n, pan_tot = cl["PanAfrican"]
            ooa_n, ooa_tot = cl["OutOfAfrica"]
            pan_f = pan_n / pan_tot
            ooa_f = ooa_n / ooa_tot
            # Africa-enriched check: African freq > Non-African freq (and at least 1% in Africa)
            if pan_f < 0.01 or pan_f <= ooa_f:
                continue
            # Also exclude majority-African ordinary cluster unless it is strongly Africa-enriched vs OOA
            # (e.g., Durvasula 2020 reports 67-85% in YRI/MSL, which is fine if OOA is much lower!)
            ratio = float(cl["ratio"])
            # Score: prioritize African-only / strongly Africa-enriched + high divergence ratio + decent tract
            enr = pan_f / max(ooa_f, 0.0005)
            afr_only_bonus = 2.0 if ooa_f < 0.005 else (1.3 if ooa_f < 0.05 else 1.0)
            nd = int(cl.get("n_diag_sites", 0))
            tkb = float(cl.get("tract_kb", 0.0))
            score = ratio * afr_only_bonus * (1.0 + 0.02 * min(nd, 80)) * (1.0 if tkb >= 5.0 else 0.5)
            rec = {
                "w0": int(w0), "w1": int(w1),
                "cluster": int(cl["cluster"]), "n": int(cl["n"]),
                "kind": cl["kind"], "ratio": round(ratio, 3),
                "pan_n": pan_n, "pan_tot": pan_tot, "pan_f": round(pan_f, 4),
                "ooa_n": ooa_n, "ooa_tot": ooa_tot, "ooa_f": round(ooa_f, 4),
                "me_n": cl["MiddleEast"][0], "me_tot": cl["MiddleEast"][1],
                "pap_n": cl["Papuan"][0], "pap_tot": cl["Papuan"][1],
                "san_n": cl["SanMbuti"][0], "san_tot": cl["SanMbuti"][1],
                "tract_start": int(cl.get("tract_start", w0)),
                "tract_end": int(cl.get("tract_end", w1)),
                "tract_kb": round(tkb, 2),
                "n_diag_sites": nd,
                "score": round(score, 3),
            }
            all_hits.append(rec)
            if score > best_score:
                best_score = score
                best = (rec, cl["members"])

    if best is None:
        print(f"  -> {cid}: NO Africa-enriched cluster found in {len(windows)} windows", flush=True)
        return {"id": cid, "group": c["group"], "ch": ch, "b38": b38, "e38": e38, "status": "no_afr_block", "n_windows": len(windows)}

    rec, members = best
    # Define evaluation block: use tract if >= 10 kb, else expand symmetrically to at least 15 kb (capped to window)
    ts, te = rec["tract_start"], rec["tract_end"]
    if te - ts < 10000:
        mid = (ts + te) // 2
        ts = max(rec["w0"], mid - 7500)
        te = min(rec["w1"], mid + 7500)
    # Clamp to <= 45 kb so clock is directly comparable to chr10 D (34.3 kb)
    if te - ts > 45000:
        mid = (ts + te) // 2
        ts, te = mid - 20000, mid + 20000

    # Save slice & member indices for Step 2 (molecular clock) and Step 3 (Ballito Bay A)
    m_blk = (pos >= ts) & (pos <= te)
    pos_b = pos[m_blk]
    refs_b = [refs[i] for i in np.where(m_blk)[0]]
    alts_b = [alts[i] for i in np.where(m_blk)[0]]
    H_b = H[m_blk]
    mem_mask = np.zeros(NHID, dtype=bool)
    mem_mask[members] = True
    np.savez_compressed(
        Z8 + f"results/slice_{cid}.npz",
        pos=pos_b,
        refs=np.array(refs_b),
        alts=np.array(alts_b),
        H=np.packbits(H_b, axis=1),
        nhap=NHID,
        mem_mask=mem_mask,
        ts=ts, te=te,
    )
    print(f"  -> {cid}: BEST {rec['kind']} chr{ch}:{ts}-{te} ({(te-ts)/1e3:.1f}kb) | ratio={rec['ratio']:.2f}x | AFR={rec['pan_f']*100:.1f}% OOA={rec['ooa_f']*100:.2f}% | diag={rec['n_diag_sites']} sites", flush=True)
    rec.update({"id": cid, "group": c["group"], "ch": ch, "eval_b38": int(ts), "eval_e38": int(te), "eval_kb": round((te-ts)/1e3, 2), "status": "ok", "n_windows": len(windows), "n_hits": len(all_hits)})
    return rec

out = []
for c in CANDIDATES:
    try:
        out.append(scan_region(c))
    except Exception as ex:
        print(f"ERR {c['id']}: {ex}", flush=True)
        out.append({"id": c["id"], "status": "error", "error": str(ex)})

json.dump(out, open(Z8 + "results/scan_summary.json", "w"), indent=2)
print(f"\nDONE Step 1. Total bytes downloaded: {L.used()} ({L.used()/1e6:.2f} MB)", flush=True)
