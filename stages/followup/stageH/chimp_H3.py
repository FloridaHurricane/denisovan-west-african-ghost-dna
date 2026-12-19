# Stage H3a: human-chimp divergence per 1-kb stage E bin from the UCSC hg19/panTro4 netted axt alignments (streamed, nothing stored).
# Source: https://hgdownload.soe.ucsc.edu/goldenPath/hg19/vsPanTro4/axtNet/chr*.hg19.panTro4.net.axt.gz (chimp panTro4, CSAC 2.1.4; blastz/axtChain/netting).
import numpy as np, urllib.request, zlib, sys, time, os
from multiprocessing import Pool
H = "/workspace/ghost-dna/followup/stageH/"
B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz"); nbin = len(B["piece"]); CHR = B["chrom"].astype(str); BS = B["bin_start"].astype(np.int64)
LUT = np.zeros(256, np.uint8)
for i, b in enumerate(b"ACGT"): LUT[b] = i + 1; LUT[b + 32] = i + 1
def work(ch):
    idx = np.nonzero(CHR == ch)[0]; o = np.argsort(BS[idx]); idx = idx[o]; st = BS[idx]
    al = np.zeros(nbin, np.int32); mm = np.zeros(nbin, np.int32); nbytes = 0
    url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/vsPanTro4/axtNet/chr%s.hg19.panTro4.net.axt.gz" % ch
    d = zlib.decompressobj(31); resp = urllib.request.urlopen(url, timeout=300); buf = b""; hdr = None; tseq = None
    def block(h, t, q):
        s0 = int(h[2]); ta = LUT[np.frombuffer(t, np.uint8)]; qa = LUT[np.frombuffer(q, np.uint8)]
        pos0 = s0 - 1 + np.cumsum(ta > 0) - 1   # 0-based hg19 position of each column's target base
        okc = (ta > 0) & (qa > 0)
        if not okc.any(): return
        p = pos0[okc]; j = np.searchsorted(st, p, "right") - 1; v = (j >= 0) & (p < st[np.maximum(j, 0)] + 1000)
        if not v.any(): return
        ids = idx[j[v]]; al_ = np.bincount(ids, minlength=nbin); mm_ = np.bincount(ids, weights=(ta[okc][v] != qa[okc][v]), minlength=nbin)
        al[:] += al_.astype(np.int32); mm[:] += mm_.astype(np.int32)
    while True:
        chunk = resp.read(1 << 20)
        if not chunk: break
        nbytes += len(chunk); buf += d.decompress(chunk); lines = buf.split(b"\n"); buf = lines.pop()
        for ln in lines:
            if ln.startswith(b"#") or not ln: continue
            if hdr is None: hdr = ln.split(); continue
            if tseq is None: tseq = ln; continue
            if hdr[1].decode() == "chr" + ch and int(hdr[3]) >= st[0] and int(hdr[2]) <= st[-1] + 1000: block(hdr, tseq, ln)
            hdr = None; tseq = None
    return ch, al, mm, nbytes
if __name__ == "__main__":
    chs = sorted(set(CHR.tolist()), key=int); AL = np.zeros(nbin, np.int64); MM = np.zeros(nbin, np.int64); tot = 0; t0 = time.time()
    with Pool(4) as pool:
        for ch, a, m, nb in pool.imap_unordered(work, chs[::-1]):
            AL += a; MM += m; tot += nb; print("chr%s %.0f MB %.0fs" % (ch, nb / 1e6, time.time() - t0), flush=True)
            open(H + "bytes_H.log", "a").write("axtNet_chr%s\t%d\n" % (ch, nb))
    np.savez_compressed(H + "results/stageH3_chimp_bins.npz", aligned=AL, mismatch=MM); print("FINISHED total %.3f GB; mean divergence %.4f" % (tot / 1e9, MM.sum() / max(AL.sum(), 1)), flush=True)
