# Stage H3b: haplotype data for d_max. Stream ALL biallelic SNPs of the stage E pieces (shared units S and control pool P) for the 106
# 1KG YRI individuals (212 haplotypes) from gnomAD HGDP+1KG phased v2 (hg38; Koenig 2024), map back to hg19 bins with UCSC hg38ToHg19 chain.
import numpy as np, pysam, gzip, os, sys, time, json
from multiprocessing import Pool
H = "/workspace/ghost-dna/followup/stageH/"; SC = H + "scratch/"
URL = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
SAMPLES = json.load(open("/workspace/ghost-dna/followup/stageG/results/yri_samples.json"))
B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz")
PCS = {}
for c, p, s in zip(B["chrom"], B["piece"], B["bin_start"]):
    a = PCS.setdefault(int(p), [str(c), int(s), int(s)]); a[1] = min(a[1], int(s)); a[2] = max(a[2], int(s) + 1000)
def load_chain(fn):
    # blocks of the hg38 -> hg19 chain (same-strand): arrays (t_start, q_start, size) per target chromosome
    Bk = {}; cur = None
    with gzip.open(fn, "rt") as f:
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain": cur = (t[2], t[7], t[9]); tp, qp = int(t[5]), int(t[10]); continue
            sz = int(t[0])
            if cur[2] == "+": Bk.setdefault(cur[0], []).append((tp, qp, sz, cur[1]))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return Bk
CH = None
def lift_arr(bk, pos0):
    a = np.array([(x[0], x[1], x[2]) for x in bk]); o = np.argsort(a[:, 0]); a = a[o]; names = np.array([bk[i][3] for i in o])
    i = np.searchsorted(a[:, 0], pos0, "right") - 1; ii = np.maximum(i, 0); ok = (i >= 0) & (pos0 < a[ii, 0] + a[ii, 2])
    return np.where(ok, a[ii, 1] + (pos0 - a[ii, 0]), -1), names[ii]
def work(ch):
    t0 = time.time(); f = pysam.VariantFile(URL % ch); f.subset_samples(SAMPLES); n = len(SAMPLES)
    out_p, out_q, out_h = [], [], []; nrec = 0
    for p, (c, s, e) in PCS.items():
        if c != ch: continue
        # hg19 piece -> hg38 span via lifting the two ends (stage G chain, hg19->hg38)
        lo, hi = LIFT[(ch, p)]
        if lo < 0: continue
        for rec in f.fetch("chr" + ch, lo, hi):
            nrec += 1
            if len(rec.ref) != 1 or len(rec.alts or ()) != 1 or len(rec.alts[0]) != 1: continue
            g = [x for s_ in SAMPLES for x in rec.samples[s_]["GT"]]
            if None in g: continue
            k = sum(g)
            if k == 0 or k == len(g): continue
            out_p.append(p); out_q.append(rec.pos); out_h.append(np.packbits(np.array(g, np.uint8)))
    return ch, np.array(out_p, np.int32), np.array(out_q, np.int64), (np.array(out_h) if out_h else np.zeros((0, 27), np.uint8)), nrec, time.time() - t0
LIFT = {}
if __name__ == "__main__":
    import fetch_H as FH
    # hg19 piece ends -> hg38 via hg19ToHg38 chain (blocks), reuse stage G logic
    sys.path.insert(0, "/workspace/ghost-dna/followup/stageG")
    import importlib.util
    spec = importlib.util.spec_from_file_location("G_fetch", "/workspace/ghost-dna/followup/stageG/fetch_G.py")
    chain19 = {}; cur = None
    with gzip.open(SC + "hg19ToHg38.over.chain.gz", "rt") as fh:
        for line in fh:
            t = line.split()
            if not t: continue
            if t[0] == "chain": cur = (t[2], t[7], t[9]); tp, qp = int(t[5]), int(t[10]); continue
            sz = int(t[0])
            if cur[2] == "+" and cur[0] == cur[1]: chain19.setdefault(cur[0], []).append((tp, qp, sz))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    ch19 = {k: np.array(sorted(v)) for k, v in chain19.items()}
    def l19(c, p0):
        b = ch19["chr" + c]; i = np.searchsorted(b[:, 0], p0, "right") - 1
        if i < 0: return -1
        return int(b[i, 1] + min(p0 - b[i, 0], b[i, 2] - 1)) if True else -1
    for p, (c, s, e) in PCS.items():
        lo, hi = l19(c, s), l19(c, e - 1) + 1
        LIFT[(c, p)] = (lo, hi) if lo >= 0 and 0 < hi - lo < 3 * (e - s) else (-1, -1)
    print("pieces", len(PCS), "lifted", sum(v[0] >= 0 for v in LIFT.values()), flush=True)
    chs = sorted(set(v[0] for v in PCS.values()), key=lambda c: -sum(1 for v in PCS.values() if v[0] == c))
    if len(sys.argv) > 1: chs = [sys.argv[1]]
    res = []
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for r in pool.imap_unordered(work, chs): res.append(r); print("chr%s sites %d records %d %.0fs" % (r[0], len(r[1]), r[4], r[5]), flush=True)
    np.savez_compressed(H + "scratch/yri_hap_" + (sys.argv[1] if len(sys.argv) > 1 else "all") + ".npz", piece=np.concatenate([r[1] for r in res]), pos38=np.concatenate([r[2] for r in res]), hap=np.concatenate([r[3] for r in res]),
                        chrom=np.concatenate([np.full(len(r[1]), r[0]) for r in res]))
    print("FINISHED", flush=True)
