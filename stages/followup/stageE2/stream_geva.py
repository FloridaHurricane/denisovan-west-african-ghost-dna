# Stage E2: stream the GEVA Atlas of Variant Age (Albers & McVean 2020, PLoS Biol 18:e3000586; human.genome.dating, CC BY 4.0)
# bulk files atlas.chrN.csv.gz sequentially, never stored; keep only rows in the 1-kb bins of the stage E S pieces and pool pieces (hg19). UNTESTED-HYPOTHESIS WORK.
import numpy as np, subprocess, zlib, os, sys, time, gzip, fcntl
from multiprocessing import Pool
E2 = "/workspace/ghost-dna/followup/stageE2/"; OUT = E2 + "scratch/geva/"; os.makedirs(OUT, exist_ok=True)
LOG = E2 + "bytes_E2.log"
Z = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz")
ch = Z["chrom"]; bs = Z["bin_start"]; cls = Z["cls"]
bins = {}
for c in set(ch.tolist()): m = ch == c; bins[c] = set(((bs[m]) // 1000).tolist())   # bin_start is the 0-based start of the 1-kb bin: positions bs+1..bs+1000 -> (pos-1)//1000
def rec(n, tag):
    with open(LOG, "a") as f: fcntl.flock(f, fcntl.LOCK_EX); f.write("%d\t%s\tstream\n" % (n, tag)); fcntl.flock(f, fcntl.LOCK_UN)
def work(c):
    fn = OUT + "chr%s.csv.gz" % c
    if os.path.exists(fn): return c, "exists", 0, 0
    B = bins[c]; t0 = time.time()
    p = subprocess.Popen(["curl", "-sS", "-f", "-N", "-m", "3000", "https://human.genome.dating/bulk/atlas.chr%s.csv.gz" % c], stdout=subprocess.PIPE)
    d = zlib.decompressobj(31); nb = 0; rest = b""; kept = 0; seen = 0
    with gzip.open(fn + ".tmp", "wb") as o:
        while True:
            buf = p.stdout.read(1 << 20)
            if not buf: break
            nb += len(buf); txt = rest + d.decompress(buf); k = txt.rfind(b"\n")
            if k < 0: rest = txt; continue
            rest = txt[k + 1:]
            for l in txt[:k].split(b"\n"):
                if not l or l[0] == 35 or l[0] == 86: continue
                f = l.split(b",", 3)
                try: pos = int(f[2])
                except: continue
                seen += 1
                if (pos - 1) // 1000 in B: o.write(l + b"\n"); kept += 1
    rc = p.wait(); rec(nb, "geva_chr%s" % c)
    if rc != 0: return c, "CURLFAIL %d" % rc, nb, kept
    os.replace(fn + ".tmp", fn); return c, "ok seen %d kept %d %.0fs" % (seen, kept, time.time() - t0), nb, kept
if __name__ == "__main__":
    order = [str(c) for c in (2, 1, 3, 4, 6, 5, 7, 10, 8, 9, 11, 12, 13, 14, 15, 16, 17, 18, 20, 19, 21, 22)]
    done = 0
    with Pool(int(os.environ.get("NPROC", 6))) as pool:
        for c, msg, nb, kept in pool.imap_unordered(work, order):
            done += 1; print(done, "chr", c, msg, "bytes %.3f GB" % (nb / 1e9), flush=True)
    print("FINISHED", flush=True)
