#!/usr/bin/env python3
"""GD-56 / Neon diagnostic: genome-wide distribution of the catalog divergence dbo10 in REAL 1000G data.
Random 34-kb windows on hg19 autosomes; streams 1000G phase 3 genotypes (AFR 661, OOA = EUR+EAS+SAS)
and applies the catalog Tier-1 block-finding rules exactly as the simulations do.
Records, per window: U = all biallelic SNVs, denominator 34,000;
 M = SNVs inside the archaic joint (Denisova AND Vindija) callable mask, denominator = mask bp (+ strict mask check).
Only summary numbers are kept; no genotypes stored. UNTESTED HYPOTHESIS WORK."""
import os, sys, gzip, json, time
import numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
import elib as L
F5 = "/workspace/ghost-dna/catalog/followup5/"
SCR = F5 + "scratch_real/"; os.makedirs(SCR, exist_ok=True)
L.LOG = F5 + "bytes_followup5.log"; L.LIMIT = 1_500_000_000
G1K = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
NWIN = int(sys.argv[1]) if len(sys.argv) > 1 else 400
WIN = 34000
BASE2 = {b"A", b"C", b"G", b"T"}
HGLEN = {"1":249250621,"2":243199373,"3":198022430,"4":191154276,"5":180915260,"6":171115067,"7":159138663,"8":146364022,
 "9":141213431,"10":135534747,"11":135006516,"12":133851895,"13":115169878,"14":107349540,"15":102531392,"16":90354753,
 "17":81195210,"18":78077248,"19":59128983,"20":63025520,"21":48129895,"22":51304566}

panel = {}
pf = SCR + "panel.txt"
if not os.path.exists(pf): open(pf, "wb").write(L.http(PANEL, tag="panel"))
for line in open(pf):
    f = line.strip().split("\t")
    if len(f) >= 3 and f[0] != "sample": panel[f[0]] = f[2]
hdr_buf = L.http(G1K % "22", 0, 120000, tag="hdr")
hdr_txt = b"".join(dd for _, _, dd in L.bgzf_iter2(hdr_buf)).decode("utf-8", "ignore")
afr_cols, ooa_cols = [], []
for line in hdr_txt.split("\n"):
    if line.startswith("#CHROM"):
        for idx, sm in enumerate(line.strip().split("\t")[9:]):
            sp = panel.get(sm, "")
            if sp == "AFR": afr_cols.append(idx)
            elif sp in ("EUR", "EAS", "SAS"): ooa_cols.append(idx)
        break
afr_cols = np.array(afr_cols); ooa_cols = np.array(ooa_cols)
NA = 2 * len(afr_cols); NO = 2 * len(ooa_cols)
print("AFR", len(afr_cols), "OOA", len(ooa_cols), flush=True)

tbi = {}
for ch in HGLEN:
    fn = SCR + "1kg_chr%s.tbi" % ch
    if not os.path.exists(fn): open(fn, "wb").write(gzip.decompress(L.http((G1K % ch) + ".tbi", tag="tbi")))
    tbi[ch] = L.parse_tbi(open(fn, "rb").read())

def fetch_range_text(ch, s, e):
    lin = tbi[ch][ch][1]
    v0 = lin[min(s >> 14, len(lin) - 1)]
    ei = min((e >> 14) + 1, len(lin) - 1)
    a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 400000)
    target = est + 70000
    texts = []; first = True; nxt = a
    for _ in range(8):
        buf = L.http(G1K % ch, nxt, target, tag="1kg_" + ch)
        cons = 0; eof = False
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs
            if len(dd) == 0: eof = True; break
            if first:
                dd = dd[v0 & 0xffff:]; first = False
            texts.append(dd)
        if eof or len(buf) < target - nxt + 1 or cons == 0: break
        if L.last_pos(b"".join(texts[-2:])) >= e: break
        nxt += cons; target = nxt + 300000
    return b"".join(texts)

# masks (hg19)
def load_bed(pattern):
    out = {}
    for ch in HGLEN:
        a = np.loadtxt(pattern % ch, dtype=np.int64, usecols=(1, 2))
        out[ch] = a[np.argsort(a[:, 0])]
    return out
def merge(iv):
    iv = iv[np.argsort(iv[:, 0])]; out = []; cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce: ce = max(ce, e)
        else: out.append((cs, ce)); cs, ce = s, e
    out.append((cs, ce)); return np.array(out, dtype=np.int64)
def intersect(A, B):
    out = []; i = j = 0
    while i < len(A) and j < len(B):
        s = max(A[i, 0], B[j, 0]); e = min(A[i, 1], B[j, 1])
        if e > s: out.append((s, e))
        if A[i, 1] < B[j, 1]: i += 1
        else: j += 1
    return np.array(out, dtype=np.int64).reshape(-1, 2)
ARCH = {ch: intersect(merge(np.loadtxt(F5 + "maps/archmask/Denisova_chr%s_mask.bed.gz" % ch, dtype=np.int64, usecols=(1, 2))),
                      merge(np.loadtxt(F5 + "maps/archmask/Vindija33.19_chr%s_mask.bed.gz" % ch, dtype=np.int64, usecols=(1, 2)))) for ch in HGLEN}
STRICT = load_bed(F5 + "maps/strict_mask_hg19.bed") if "%s" in "" else None
sb = {}
for line in open(F5 + "maps/strict_mask_hg19.bed"):
    f = line.split("\t"); sb.setdefault(f[0].replace("chr", ""), []).append((int(f[1]), int(f[2])))
STRICT = {ch: merge(np.array(v, dtype=np.int64)) for ch, v in sb.items()}
def cover(iv, s, e):
    i = np.searchsorted(iv[:, 1], s, side="right"); tot = 0
    while i < len(iv) and iv[i, 0] < e:
        tot += max(0, min(e, iv[i, 1]) - max(s, iv[i, 0])); i += 1
    return tot
def in_iv(iv, pos):
    i = np.searchsorted(iv[:, 0], pos, side="right") - 1
    return (i >= 0) & (pos < iv[np.clip(i, 0, None), 1])

LUT = np.zeros(256, dtype=np.uint8); LUT[ord("1")] = 1
def haps(gts, cols):
    a = np.frombuffer(b"".join(gts[c][:3] for c in cols), dtype=np.uint8).reshape(-1, 3)
    return np.concatenate([LUT[a[:, 0]], LUT[a[:, 2]]])  # NOTE order differs from per-sample interleave; irrelevant for means

def blockstats(A, O):
    """A: sites x AFR haps, O: sites x OOA haps (0/1). Returns dict or skip reason."""
    if A.shape[0] < 30: return {"skip": "few_poly"}
    fa = A.mean(1); fo = O.mean(1)
    d1 = (fa >= 0.025) & (fo <= 0.01); d2 = (fa <= 0.975) & (fo >= 0.99)
    idx = np.where(d1 | d2)[0]
    if len(idx) < 15: return {"skip": "few_priv"}
    P = A[idx].astype(np.float32).copy(); P[d2[idx]] = 1 - P[d2[idx]]
    Pc = P - P.mean(1, keepdims=True)
    u = np.ones(len(idx), np.float32)
    for _ in range(12):
        v = Pc.T @ u; nv = np.linalg.norm(v)
        if nv < 1e-8: break
        u = Pc @ v; nu = np.linalg.norm(u)
        if nu < 1e-8: break
        u /= nu
    if u.sum() < 0: u = -u
    core = u > 0.25 * u.max()
    if core.sum() < 10: core = np.ones(len(idx), bool)
    sa = P[core].mean(0)
    Po = O[idx].astype(np.float32).copy(); Po[d2[idx]] = 1 - Po[d2[idx]]
    so = Po[core].mean(0)
    thr = max(0.35, 0.5 * float(np.percentile(sa, 99)))
    blk = sa >= thr; ordd = sa <= 0.15
    nb = int(blk.sum())
    if nb == 0 or ordd.sum() < 100: return {"skip": "no_clean_cluster", "nb": nb}
    pb = A[:, blk].mean(1); po = A[:, ordd].mean(1)
    dbo = float((pb * (1 - po) + (1 - pb) * po).sum())
    return {"nb": nb, "simrule": bool(nb >= int(0.05 * NA) and nb <= int(0.30 * NA)), "catrule": bool(nb >= 10),
            "f_ooa": float((so >= thr).mean()), "dbo": dbo, "n_poly": int(A.shape[0])}

rng = np.random.default_rng(20261218)
chs = list(HGLEN); wts = np.array([HGLEN[c] for c in chs], float); wts /= wts.sum()
wins = []
while len(wins) < NWIN:
    ch = rng.choice(chs, p=wts); s = int(rng.integers(3_000_000, HGLEN[ch] - 3_000_000 - WIN))
    wins.append((ch, s))
out = []
T0 = time.time()
for k, (ch, s) in enumerate(wins):
    e = s + WIN  # catalog uses pos0..pos1 inclusive range checks pos<=pos1; negligible
    txt = fetch_range_text(ch, s, e)
    pos = []; AA = []; OO = []
    for line in txt.split(b"\n"):
        if not line or line[0] == 35: continue
        f = line.split(b"\t")
        if len(f) < 10: continue
        p = int(f[1])
        if p < s or p > e: continue
        if len(f[3]) != 1 or len(f[4]) != 1 or f[3] not in BASE2 or f[4] not in BASE2: continue
        g = f[9:]
        AA.append(haps(g, afr_cols)); OO.append(haps(g, ooa_cols)); pos.append(p - 1)  # 0-based
    pos = np.array(pos, dtype=np.int64)
    rec = {"chr": ch, "start": s, "n_snv": len(pos)}
    if len(pos):
        A = np.vstack(AA).astype(np.float32); O = np.vstack(OO).astype(np.float32)
        keep = (A.sum(1) + O.sum(1)) > 0
        A = A[keep]; O = O[keep]; pos = pos[keep]
    else:
        A = np.zeros((0, NA), np.float32); O = np.zeros((0, NO), np.float32)
    rU = blockstats(A, O); rU = dict(rU)
    if "dbo" in rU: rU["dbo10"] = rU.pop("dbo") * 10000.0 / WIN
    rec["U"] = rU
    ncall = cover(ARCH[ch], s, e); nstrict = cover(STRICT[ch], s, e)
    rec["arch_call"] = int(ncall); rec["strict_call"] = int(nstrict)
    if ncall < 12000: rec["M"] = {"skip": "low_call"}
    else:
        mk = in_iv(ARCH[ch], pos) if len(pos) else np.zeros(0, bool)
        rM = dict(blockstats(A[mk], O[mk]))
        if "dbo" in rM: rM["dbo10"] = rM.pop("dbo") * 10000.0 / ncall
        rec["M"] = rM
    out.append(rec)
    if k % 25 == 24: print(k + 1, "%.0fs" % (time.time() - T0), "MB", round(L.used() / 1e6, 1), flush=True)
json.dump({"note": "UNTESTED HYPOTHESIS WORK", "n_windows": len(out), "windows": out}, open(F5 + "results/real_random_windows_dbo.json", "w"))
print("done", "%.0fs" % (time.time() - T0), "MB", round(L.used() / 1e6, 1), "bytes_total_log see log", flush=True)
