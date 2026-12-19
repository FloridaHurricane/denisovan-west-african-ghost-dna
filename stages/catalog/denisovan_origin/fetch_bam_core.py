#!/usr/bin/env python3
"""GD-63 Test #3: stream BAM reads over the 34-kb CORE of each of the 34 stretches from
 Chagyrskaya 8 Neanderthal (chrN.rh.bam, MPI-EVA; the Chagyrskaya VCF is plain gzip, not tabix-sliceable) and
 Ballito Bay A (ENA ERR2126376). Stores per-position base counts + one pseudo-haploid draw (seeded). Single-threaded. UNTESTED HYPOTHESIS WORK."""
import sys, os, csv, struct, bisect, numpy as np, pysam
sys.path.insert(0, "/workspace/ghost-dna/ancient"); import common as C
O = "/workspace/ghost-dna/catalog/denisovan_origin/"; SC = O + "scratch/step34/"; LOG = O + "bytes_step3_step4.log"
SRC = {"chag": ("https://cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/chr%s.rh.bam", "https://cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/chr%s.rh.bam.bai"),
       "ballito": (C.BAMS["baa001-dr"], C.BAMS["baa001-dr"] + ".bai")}
BASES = "ACGT"
def used(): return sum(int(l.split("\t")[0]) for l in open(LOG) if l.strip())
def get_bai(tag, ch):
    fn = SC + "%s_%s.bai" % (tag, ch if tag == "chag" else "all")
    if not os.path.exists(fn):
        url = SRC[tag][1] % ch if tag == "chag" else SRC[tag][1]
        open(fn, "wb").write(C.http(url, log=LOG))
    return C.parse_bai(open(fn, "rb").read())
def fetch_reads(tag, ch, beg, end):
    refs = get_bai(tag, ch); ri = int(ch) - 1
    url = SRC[tag][0] % ch if tag == "chag" else SRC[tag][0]
    bins, lin = refs[ri]
    cs = C.chunks_for(bins, lin, beg, end + 200)
    if not cs: return b""
    v0 = min(x for x, y in cs)
    return C.fetch_until(url, v0, C.bam_stop(ri, end + 200), LOG) if hasattr(C, "fetch_until") else None
sys.path.insert(0, "/workspace/ghost-dna/ancient")
import importlib.util
spec = importlib.util.spec_from_file_location("fp", "/workspace/ghost-dna/ancient/fetch_pileup.py")
# reuse fetch_until/bam_stop definitions without running the pileup main: exec only function defs
src = open("/workspace/ghost-dna/ancient/fetch_pileup.py").read().split('if __name__=="__main__":')[0]
ns = {}; exec(src, ns)
fetch_until = ns["fetch_until"]; bam_stop = ns["bam_stop"]
def reads_text(tag, ch, beg, end):
    refs = get_bai(tag, ch); ri = int(ch) - 1
    url = SRC[tag][0] % ch if tag == "chag" else SRC[tag][0]
    bins, lin = refs[ri]
    cs = C.chunks_for(bins, lin, beg, end + 300)
    if not cs: return b"", ri
    v0 = min(x for x, y in cs)
    return fetch_until(url, v0, bam_stop(ri, end + 300), LOG), ri
SEQ = "=ACMGRSVTWYHKDBN"
def pileup(txt, ri, positions, minmq, rng):
    P = list(positions); n = len(P); cnt = np.zeros((n, 4), np.int16); draw = np.full(n, -1, np.int8); nseen = np.zeros(n, np.int16)
    p = 0; N = len(txt)
    while p + 8 <= N:
        bs = struct.unpack_from("<i", txt, p)[0]
        if p + 4 + bs > N: break
        refID, pos, lrn, mapq, _bin, ncig, flag, lseq = struct.unpack_from("<iiBBHHHi", txt, p + 4)
        rec = p + 4; p += 4 + bs
        if refID != ri: break
        if flag & 0xF04 or mapq < minmq: continue
        k = bisect.bisect_left(P, pos)
        if k >= n or P[k] > pos + lseq + 60: continue
        q = rec + 32 + lrn
        cig = struct.unpack_from("<%dI" % ncig, txt, q); q += 4 * ncig
        seqo = q; qualo = q + (lseq + 1) // 2
        rpos = pos; qpos = 0
        for cv in cig:
            op = cv & 15; L = cv >> 4
            if op in (0, 7, 8):
                kk = bisect.bisect_left(P, rpos)
                while kk < n and P[kk] < rpos + L:
                    qi = qpos + (P[kk] - rpos)
                    if txt[qualo + qi] >= 30:
                        bb = txt[seqo + (qi >> 1)]; code = (bb >> 4) if (qi & 1) == 0 else (bb & 15)
                        b = SEQ[code]
                        if b in BASES:
                            bi = BASES.index(b); cnt[kk, bi] += 1
                            nseen[kk] += 1
                            if rng.random() < 1.0 / nseen[kk]: draw[kk] = bi   # reservoir: uniform random read
                    kk += 1
                rpos += L; qpos += L
            elif op in (2, 3): rpos += L
            elif op in (1, 4): qpos += L
    return cnt, draw
which = sys.argv[1]
rows = [r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
rng = np.random.default_rng(63)
for r in rows:
    nm, ch, b, e = r["id"], r["ch"], int(r["b38"]), int(r["e38"])
    out = SC + "%s_%s.npz" % (which, nm)
    if os.path.exists(out): continue
    if used() > 450e6: print("BUDGET"); break
    w = np.load(O + "windows/%s.npz" % nm)
    m = (w["pos"] >= b) & (w["pos"] <= e) & (w["pos19"] > 0)
    p19 = w["pos19"][m]; p38 = w["pos"][m]
    o = np.argsort(p19); p19 = p19[o]; p38 = p38[o]
    u0 = used()
    txt, ri = reads_text(which, ch, int(p19.min()) - 5, int(p19.max()) + 5)
    mq = 25 if which == "chag" else 30
    cnt, draw = pileup(txt, ri, (p19 - 1).tolist(), mq, rng)
    np.savez_compressed(out, pos19=p19, pos38=p38, cnt=cnt, draw=draw)
    print(nm, "depth median", int(np.median(cnt.sum(1))), "; bytes %.2f MB, total %.2f MB" % ((used() - u0) / 1e6, used() / 1e6), flush=True)
