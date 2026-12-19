#!/usr/bin/env python3
"""GD-58: dense real 1000G AFR 34-kb dbo10 baseline on chr19-22 (hg19), 17-kb step (same grid spacing as simulations).
Streams each chromosome VCF once from the 1000G FTP (sequential curl | inflate), keeps only AFR+OOA haplotype
bits per biallelic SNV, and applies blockstats() copied verbatim from followup5/real_random_windows.py.
Stores only per-window summary numbers. UNTESTED HYPOTHESIS WORK.
Usage: scan_dense_real.py 19 20 21 22"""
import os, sys, json, time, subprocess, zlib, gzip
import numpy as np
F5 = "/workspace/ghost-dna/catalog/followup5/"; OUT = "/workspace/ghost-dna/catalog/followup6/baseline/results/"
LOG = "/workspace/ghost-dna/catalog/followup6/baseline/bytes_followup6.log"
WIN, STEP = 34000, 17000
BASE2 = {b"A", b"C", b"G", b"T"}
src = open(F5 + "real_random_windows.py").read()
ns = {"np": np, "NA": 1322, "NO": 2992}
exec(src[src.index("LUT = np.zeros"):src.index("rng = np.random.default_rng")], ns)
blockstats = ns["blockstats"]
# masks (hg19), same loading as real_random_windows.py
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
def cover(iv, s, e):
    i = np.searchsorted(iv[:, 1], s, side="right"); tot = 0
    while i < len(iv) and iv[i, 0] < e:
        tot += max(0, min(e, iv[i, 1]) - max(s, iv[i, 0])); i += 1
    return tot
def in_iv(iv, pos):
    i = np.searchsorted(iv[:, 0], pos, side="right") - 1
    return (i >= 0) & (pos < iv[np.clip(i, 0, None), 1])
panel = {}
for line in open(F5 + "scratch_real/panel.txt"):
    f = line.strip().split("\t")
    if len(f) >= 3: panel[f[0]] = f[2]
sb = {}
for line in open(F5 + "maps/strict_mask_hg19.bed"):
    f = line.split("\t"); sb.setdefault(f[0].replace("chr", ""), []).append((int(f[1]), int(f[2])))
URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"

def eval_window(ch, s, pos, A, O, ARCH, STRICT, NA):
    e = s + WIN
    i0 = np.searchsorted(pos, s - 1, side="left"); i1 = np.searchsorted(pos, e - 1, side="right")  # p in [s, e] as 1-based like random script
    p = pos[i0:i1]; Aw = A[i0:i1]; Ow = O[i0:i1]
    rec = {"chr": ch, "start": s, "n_snv": int(len(p))}
    if len(p):
        keep = (Aw.sum(1) + Ow.sum(1)) > 0
        Aw = Aw[keep]; Ow = Ow[keep]; p = p[keep]
    rU = dict(blockstats(Aw.astype(np.float32), Ow.astype(np.float32)))
    if "dbo" in rU: rU["dbo10"] = rU.pop("dbo") * 10000.0 / WIN
    rec["U"] = rU
    ncall = cover(ARCH, s, e); nstrict = cover(STRICT, s, e)
    rec["arch_call"] = int(ncall); rec["strict_call"] = int(nstrict)
    if ncall < 12000: rec["M"] = {"skip": "low_call"}
    else:
        mk = in_iv(ARCH, p) if len(p) else np.zeros(0, bool)
        rM = dict(blockstats(Aw[mk].astype(np.float32), Ow[mk].astype(np.float32)))
        if "dbo" in rM: rM["dbo10"] = rM.pop("dbo") * 10000.0 / ncall
        rec["M"] = rM
    # private-variant counts used by the Tier-1 candidate preselection (2-kb-bin screen proxies)
    if len(p):
        fa = Aw.mean(1); fo = Ow.mean(1)
        rec["afr10_ooa0"] = int(((fa >= 0.10) & (fo == 0)).sum())
        rec["afr08_ooa0"] = int(((fa >= 0.08) & (fo == 0)).sum())
    else:
        rec["afr10_ooa0"] = 0; rec["afr08_ooa0"] = 0
    return rec

for ch in sys.argv[1:]:
    ARCH = intersect(merge(np.loadtxt(F5 + "maps/archmask/Denisova_chr%s_mask.bed.gz" % ch, dtype=np.int64, usecols=(1, 2))),
                     merge(np.loadtxt(F5 + "maps/archmask/Vindija33.19_chr%s_mask.bed.gz" % ch, dtype=np.int64, usecols=(1, 2))))
    STRICT = merge(np.array(sb[ch], dtype=np.int64))
    proc = subprocess.Popen(["curl", "-s", "--fail", "--retry", "8", "--retry-all-errors", "--retry-delay", "5", "--speed-limit", "1000", "--speed-time", "120", URL % ch], stdout=subprocess.PIPE)
    class CR:
        def __init__(s_, f): s_.f = f; s_.n = 0
        def read(s_, k=-1):
            b = s_.f.read(k); s_.n += len(b); return b
        def tell(s_): return s_.n
        def seek(s_, o, w=0):
            if o == 0 and w == 0: return 0
            raise OSError('noseek')
        def seekable(s_): return False
        def readable(s_): return True
    CRD = CR(proc.stdout)
    gz = gzip.GzipFile(fileobj=CRD)  # handles concatenated BGZF members
    buf = b""; nbytes = 0; T0 = time.time()
    POS = []; AA = []; OO = []; afr = ooa = None; NA = None
    out = []; NW = [0]; nsites = 0
    def flush_ready(upto_pos, final=False):
        next_w = NW[0]
        while True:
            s = next_w * STEP; e = s + WIN
            if not final and e > upto_pos: break
            if final and s > upto_pos: break
            pos = np.array(POS, dtype=np.int64)
            A = np.array(AA, dtype=np.uint8).reshape(-1, NA) if AA else np.zeros((0, NA), np.uint8)
            O = np.array(OO, dtype=np.uint8).reshape(-1, NO) if OO else np.zeros((0, NO), np.uint8)
            out.append(eval_window(ch, s, pos, A, O, ARCH, STRICT, NA))
            NW[0] += 1; next_w = NW[0]
            # drop sites no longer needed
            ns = next_w * STEP - 1
            k = int(np.searchsorted(pos, ns, side="left"))
            if k > 0:
                del POS[:k]; del AA[:k]; del OO[:k]
            if next_w % 500 == 0: print("chr", ch, "windows", next_w, "%.0fs" % (time.time() - T0), "MB %.0f" % (nbytes / 1e6), flush=True)
    lastpos = 0
    while True:
        c = gz.read(1 << 22)
        if not c: break
        nbytes = CRD.n
        buf += c
        lines = buf.split(b"\n"); buf = lines.pop()
        for l in lines:
            if not l or l[0] == 35:
                if l.startswith(b"#CHROM"):
                    h = [x.decode() for x in l.split(b"\t")[9:]]
                    afr = np.array([i for i, s_ in enumerate(h) if panel.get(s_) == "AFR"])
                    ooa = np.array([i for i, s_ in enumerate(h) if panel.get(s_) in ("EUR", "EAS", "SAS")])
                    NA = 2 * len(afr); NO = 2 * len(ooa)
                    print("AFR", len(afr), "OOA", len(ooa), flush=True)
                continue
            f = l.split(b"\t", 9)
            p = int(f[1]); lastpos = max(lastpos, p)
            ok = len(f[3]) == 1 and len(f[4]) == 1 and f[3] in BASE2 and f[4] in BASE2
            if ok:
                g = np.frombuffer(f[9], dtype=np.uint8)
                g = g[:4 * len(afr) + 4 * (len(f[9]) // 4)]
                a1 = (g[0::4] == 49).astype(np.uint8); a2 = (g[2::4] == 49).astype(np.uint8)
                POS.append(p - 1); AA.append(np.stack([a1[afr], a2[afr]], 1).ravel()); OO.append(np.stack([a1[ooa], a2[ooa]], 1).ravel())
                nsites += 1
            flush_ready(p)
    rc = proc.wait()
    exp = int(subprocess.run(["curl", "-sI", URL % ch], capture_output=True, text=True).stdout.lower().split("content-length:")[1].split()[0])
    if rc != 0 or nbytes != exp:
        print("INCOMPLETE chr", ch, "rc", rc, "bytes", nbytes, "expected", exp, flush=True); sys.exit(2)
    flush_ready(lastpos, final=True)
    with open(LOG, "a") as fh: fh.write("%d\t1kg_%s\tstream_seq\n" % (nbytes, ch))
    json.dump({"note": "UNTESTED HYPOTHESIS WORK", "chr": ch, "step": STEP, "win": WIN, "n_windows": len(out), "windows": out},
              open(OUT + "dense_real_chr%s.json" % ch, "w"))
    print("done chr", ch, "windows", len(out), "sites", nsites, "%.0fs" % (time.time() - T0), "MB %.1f" % (nbytes / 1e6), flush=True)
