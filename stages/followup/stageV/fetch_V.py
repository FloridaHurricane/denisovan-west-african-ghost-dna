# Stage V fetch (UNTESTED-HYPOTHESIS WORK): tiny tabix range streams of public 1000 Genomes phase 3 files.
# (1) ALL.wgs.mergedSV.v8.20130502 SV genotypes (Sudmant et al. 2015) for three windows; (2) phase 3 v5b integrated
# genotypes (SNPs + integrated SVs) for chr10:66.39-66.50 Mb to rebuild the Stage T haplotype-D labels; (3) v5b windows
# at the two other Stage T DEN loci. Bytes logged to bytes_V.log.
import sys, os, gzip, json, zlib
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
V = "/workspace/ghost-dna/followup/stageV/"; SC = V + "scratch/"; L.LOG = V + "bytes_V.log"; L.LIMIT = 0.05e9
SV = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/integrated_sv_map/ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz"
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
WIN = {"sv_chr10_66": (SV, "10", 66350000, 66650000), "sv_chr10_122": (SV, "10", 122380000, 122460000), "sv_chr1_153": (SV, "1", 153430000, 153510000),
       "kg_chr10_66": (L.KG % "10", "10", 66390000, 66500000), "kg_chr10_122": (L.KG % "10", "10", 122400000, 122440000), "kg_chr1_153": (L.KG % "1", "1", 153450000, 153490000)}
def header(url, tag):
    buf = L.http(url, 0, 600000, tag); out = b""
    for i, bs, dd in L.bgzf_iter2(buf):
        out += dd; k = out.find(b"#CHROM")
        if k >= 0 and out.find(b"\n", k) > 0: return out[k:out.find(b"\n", k)].decode().split("\t")[9:]
    raise RuntimeError("no header")
def idx(url, tag):
    t = SC + tag + ".tbi"
    if not os.path.exists(t): open(t, "wb").write(gzip.decompress(L.http(url + ".tbi", tag="index_" + tag)))
    return L.parse_tbi(open(t, "rb").read())
if __name__ == "__main__":
    os.makedirs(SC, exist_ok=True)
    if not os.path.exists(SC + "panel.txt"): open(SC + "panel.txt", "wb").write(L.http(PANEL, tag="panel"))
    hd = {}
    for nm, (url, ch, beg, end) in WIN.items():
        key = "sv" if url == SV else "kg" + ch
        if key not in hd: hd[key] = header(url, "header_" + key); refs_ = None
        refs = idx(url, key)
        v0, lin = L.start_voff(refs, ch, beg, end); out = []
        if v0 is not None:
            for l in L.fetch_until(url, v0, lin, end, nm).split(b"\n"):
                f = l.split(b"\t", 2)
                if len(f) < 3: continue
                try: p = int(f[1])
                except: continue
                if f[0].decode() != ch: continue
                if beg < p <= end: out.append(l)
                elif p > end: break
        with gzip.open(SC + nm + ".vcf.gz", "wb") as g: g.write(b"\n".join(out) + b"\n")
        print(nm, len(out), "records; used %.3f MB" % (L.used() / 1e6), flush=True)
    json.dump(hd, open(SC + "headers.json", "w"))
    print("TOTAL_MB %.3f" % (L.used() / 1e6))
