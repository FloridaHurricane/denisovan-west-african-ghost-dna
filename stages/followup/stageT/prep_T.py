# Stage T prep: 1000G VCF sample order (header, ~0.4 MB), TRACE segments overlapping the locus (local filtered tables, hg38), hg38->hg19 lift via the UCSC chain already fetched.
import sys, os, gzip, json, collections, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
T = "/workspace/ghost-dna/followup/stageT/"; SC = T + "scratch/"; L.LOG = T + "bytes_T.log"; L.LIMIT = 0.2e9
hf = SC + "kg_header.txt"
if not os.path.exists(hf):
    buf = L.http(L.KG % "22", 0, 400000, tag="kg_header"); txt = b"".join(d for _, _, d in L.bgzf_iter2(buf))
    open(hf, "w").write([l for l in txt.split(b"\n") if l.startswith(b"#CHROM")][0].decode())
samples = open(hf).read().strip().split("\t")[9:]; assert len(samples) == 2504
panel = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:3] for l in open(SC + "panel.txt") if not l.startswith("sample")}
hap_id = [s + ".hap%d" % (k + 1) for s in samples for k in (0, 1)]; hap_pop = [panel[s][0] for s in samples for k in (0, 1)]; hap_sup = [panel[s][1] for s in samples for k in (0, 1)]
# hg19 -> hg38 blocks (same-strand chain blocks) for chr10 and chr1
def chain(fn):
    B = {}
    with gzip.open(fn, "rt") as f:
        cur = None
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain": cur = (t[2], t[7], t[9], t[4]); tp, qp = int(t[5]), int(t[10]); continue
            sz = int(t[0])
            if cur[2] == "+" and cur[3] == "+" and cur[0] == cur[1]: B.setdefault(cur[0], []).append((tp, qp, sz))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return B
CH = chain(SC + "hg19ToHg38.over.chain.gz")
def to38(ch, p):
    for tp, qp, sz in CH["chr" + ch]:
        if tp <= p < tp + sz: return qp + p - tp
def to19(ch, q):
    for tp, qp, sz in CH["chr" + ch]:
        if qp <= q < qp + sz: return tp + q - qp
reg = {"chr10_main": ("10", 66300000, 66620000), "chr1_153": ("1", 153430000, 153510000), "chr10_122": ("10", 122380000, 122460000)}
out = {}
for nm, (ch, b, e) in reg.items():
    b38, e38 = to38(ch, b), to38(ch, e); segs = []
    for f, pop in (("wafr", "YRI"), ("eafr", "LWK"), ("eur", "EUR"), ("eas", "EAS"), ("sas", "SAS"), ("ocn", "OCN")):
        for l in gzip.open("/workspace/ghost-dna/overlap/trace_filtered/trace_t15000_%s.tsv.gz" % f, "rt"):
            t = l.rstrip("\n").split("\t")
            if t[0] != "chr" + ch or t[0] == "chromosome": continue
            s, e_ = int(t[1]), int(t[2])
            if e_ > b38 and s < e38: segs.append(dict(pop=pop, hap=t[6], s38=s, e38=e_, s19=to19(ch, s), e19=to19(ch, e_ - 1), label=t[5], post=float(t[4])))
    out[nm] = dict(b38=b38, e38=e38, segs=segs); print(nm, b38, e38, len(segs), collections.Counter((s["pop"], s["label"]) for s in segs).most_common(12))
json.dump(dict(hap_id=hap_id, hap_pop=hap_pop, hap_sup=hap_sup, regions=out), open(T + "scratch/prep_T.json", "w"))
print("bytes used %.2f MB" % (L.used() / 1e6))
