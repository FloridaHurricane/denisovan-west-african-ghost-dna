# Stage X part C (UNTESTED-HYPOTHESIS WORK): tabix slices of the NYGC 30x GRCh38 callsets (3,202 samples):
# phased SNV/indel/SV panel (Byrska-Bishop et al. 2022) and the Illumina ensemble SV callset (freeze V1). Bytes logged to bytes_X.log.
import sys, os, gzip, json, collections, bisect
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
X = "/workspace/ghost-dna/followup/stageX/"; SC = X + "scratch/"; L.LOG = X + "bytes_X.log"; L.LIMIT = 0.15e9
B = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
PANEL = B + "20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.%s.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
ENS = B + "20210124.SV_Illumina_Integration/1KGP_3202.Illumina_ensemble_callset.freeze_V1.vcf.gz"
CHAIN = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
def lift_setup():
    f = SC + "chain.gz"
    if not os.path.exists(f): open(f, "wb").write(L.http(CHAIN, tag="ucsc_chain"))
    blocks = collections.defaultdict(list)
    for line in gzip.open(f, "rt"):
        p = line.split()
        if not p: continue
        if p[0] == "chain": tn, ts = p[2], int(p[5]); qn, qs, qstr, qsize = p[7], int(p[10]), p[9], int(p[8]); t = ts; q = qs; continue
        sz = int(p[0]); blocks[tn].append((t, t + sz, qn, q, qstr, qsize))
        if len(p) == 3: t += sz + int(p[1]); q += sz + int(p[2])
    for k in blocks: blocks[k].sort()
    st = {k: [b[0] for b in v] for k, v in blocks.items()}
    def lift(ch, pos):
        c = "chr" + ch; v = blocks[c]; i = bisect.bisect_right(st[c], pos) - 1
        for j in range(i, max(-1, i - 50), -1):
            t0, t1, qn, q0, s, qs_ = v[j]
            if t0 <= pos < t1: o = pos - t0; return qn, (q0 + o if s == "+" else qs_ - (q0 + o) - 1)
    return lift
def header(url, tag):
    n = 800000
    while True:
        buf = L.http(url, 0, n, tag); out = b""
        for i, bs, dd in L.bgzf_iter2(buf):
            out += dd; k = out.find(b"#CHROM")
            if k >= 0 and out.find(b"\n", k) > 0: return out[k:out.find(b"\n", k)].decode().split("\t")[9:]
        n *= 2
def idx(url, tag):
    t = SC + tag + ".tbi"
    if not os.path.exists(t): open(t, "wb").write(gzip.decompress(L.http(url + ".tbi", tag="index_" + tag)))
    return L.parse_tbi(open(t, "rb").read())
def slice_(url, refs, ch, beg, end, tag, out):
    v0, lin = L.start_voff(refs, ch, beg, end); recs = []
    if v0 is not None:
        for l in L.fetch_until(url, v0, lin, end, tag).split(b"\n"):
            f = l.split(b"\t", 2)
            if len(f) < 3: continue
            try: p = int(f[1])
            except: continue
            if f[0].decode() != ch: continue
            if beg < p <= end: recs.append(l)
            elif p > end: break
    with gzip.open(out, "wb") as g: g.write(b"\n".join(recs) + b"\n")
    return len(recs)
if __name__ == "__main__":
    lift = lift_setup()
    REG = {"main": ("chr10", 64564651, 64798911), "d122": ("chr10",) , "a153": ("chr1",)}
    a = lift("10", 122410000)[1]; b = lift("10", 122430000)[1]; REG["d122"] = ("chr10", min(a, b), max(a, b))
    a = lift("1", 153460000)[1]; b = lift("1", 153480000)[1]; REG["a153"] = ("chr1", min(a, b), max(a, b)); print(REG)
    json.dump(REG, open(X + "results/regions_hg38.json", "w"))
    hdr = {}
    for nm, (ch, beg, end) in REG.items():
        for src, url in (("panel", PANEL % ch), ("ens", ENS)):
            if src == "panel" and src + ch not in hdr: hdr[src + ch] = header(url, "header_panel_" + ch)
            if src == "ens" and "ens" not in hdr: hdr["ens"] = header(url, "header_ens")
            refs = idx(url, "panel_" + ch if src == "panel" else "ens")
            n = slice_(url, refs, ch, beg, end, "%s_%s" % (src, nm), SC + "%s_%s.vcf.gz" % (src, nm)); print(src, nm, n, "records; used %.3f MB" % (L.used() / 1e6), flush=True)
    json.dump(hdr, open(SC + "headers.json", "w")); print("TOTAL_MB_so_far %.3f" % (L.used() / 1e6))
