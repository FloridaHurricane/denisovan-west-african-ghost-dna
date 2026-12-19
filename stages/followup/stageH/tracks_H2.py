# Stage H2 tracks per 1-kb bin (hg19): recombination (HapMap II GRCh37 plink maps, Beagle site), B (Murphy et al. 2023 eLife
# CADD_bestfit B-maps, hg19), accessibility (1000G 20140520 strict mask, fraction 'P').
import numpy as np, gzip
Sd = "/workspace/ghost-dna/followup/stageH/scratch/"; Hd = "/workspace/ghost-dna/followup/stageH/"
B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz"); ch = B["chrom"]; bs = B["bin_start"].astype(np.int64); n = len(bs)
REC = np.full(n, np.nan); BV = np.full(n, np.nan); ACC = np.full(n, np.nan)
for c in np.unique(ch):
    m = ch == c; s = bs[m]
    a = np.loadtxt(Sd + "plink.chr%s.GRCh37.map" % c, usecols=(2, 3)); cm = np.interp(s + 1000, a[:, 1], a[:, 0]) - np.interp(s, a[:, 1], a[:, 0]); REC[m] = cm * 1000   # cM/Mb
    bm = np.loadtxt(Sd + "CADD_bestfit/chr%s.bmap.txt" % c); ends = np.cumsum(bm[:, 1]); j = np.searchsorted(ends, s + 500, "right"); BV[m] = bm[np.minimum(j, len(bm) - 1), 0] / 1000.0
print("rec/B done", flush=True)
need = set(np.unique(ch).tolist()); cur = None; buf = []
def finish(c, seq):
    if c not in need: return
    arr = np.frombuffer(seq, dtype=np.uint8); m = ch == c
    for i in np.nonzero(m)[0]:
        w = arr[bs[i]:bs[i] + 1000]; ACC[i] = (w == ord("P")).mean() if len(w) else np.nan
with gzip.open(Sd + "strict_mask.fa.gz", "rb") as f:
    for line in f:
        if line.startswith(b">"):
            if cur is not None: finish(cur, b"".join(buf))
            cur = line[1:].split()[0].decode(); buf = []; print("mask chr", cur, flush=True)
        elif cur in need: buf.append(line.rstrip())
    if cur is not None: finish(cur, b"".join(buf))
np.savez_compressed(Hd + "results/stageH2_tracks_bins.npz", REC=REC, B=BV, ACC=ACC)
print("FINISHED", np.nanmean(REC), np.nanmean(BV), np.nanmean(ACC))
