# Stage H fetch: 1000 Genomes phase 3 sites VCF (hg19, AFR_AF, AC, AA ancestral allele), only the stage E S and P pieces.
import numpy as np, pysam, os, time
from multiprocessing import Pool
H = "/workspace/ghost-dna/followup/stageH/"
URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz")
PCS = {}
for c, p, s in zip(B["chrom"], B["piece"], B["bin_start"]):
    a = PCS.setdefault(int(p), [str(c), int(s), int(s)]); a[1] = min(a[1], int(s)); a[2] = max(a[2], int(s) + 1000)
def work(ch):
    f = pysam.VariantFile(URL); out = []
    for p, (c, s, e) in PCS.items():
        if c != ch: continue
        for r in f.fetch(c, s, e):
            if len(r.ref) != 1 or not r.alts or len(r.alts) != 1 or len(r.alts[0]) != 1: continue
            aa = (r.info.get("AA") or "").split("|")[0].upper()
            out.append((p, r.pos, int(round(r.info["AFR_AF"][0] * 1322)), int(r.info["AC"][0]), "ACGT".find(r.ref), "ACGT".find(r.alts[0]), "ACGTN-.".find(aa[:1]) if aa else -1))
    return ch, out
if __name__ == "__main__":
    chs = sorted(set(v[0] for v in PCS.values()), key=int); rows = []
    with Pool(4) as pool:
        for ch, o in pool.imap_unordered(work, chs): rows += o; print(ch, len(o), flush=True)
    a = np.array(rows, dtype=np.int64)
    np.savez_compressed(H + "results/stageH_1kg_sites.npz", piece=a[:, 0], pos=a[:, 1], afr=a[:, 2], ac=a[:, 3], ref=a[:, 4], alt=a[:, 5], aa=a[:, 6])
    print("FINISHED", len(a))
