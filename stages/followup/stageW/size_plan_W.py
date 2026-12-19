# Stage W part 2: READ-ONLY size plan for a 30x read-depth check of chr10:66.40-66.46 Mb (hg19) = hg38 below. Only one .crai (1.39 MB) was downloaded as a probe; no CRAM read data.
import gzip, bisect, collections, json, numpy as np, pandas as pd
W = "/workspace/ghost-dna/followup/stageW/"
blocks = collections.defaultdict(list)
for line in gzip.open(W + "scratch/hg19ToHg38.over.chain.gz", "rt"):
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
a = lift("10", 66424408); b = lift("10", 66458668); print("D tract hg38", a, b)
regs = {"D_tract": (66424408, 66458668), "tract_pm10kb": (66414408, 66468668), "tract_pm100kb": (66324408, 66558668), "wide_66.35-66.65": (66350000, 66650000)}
crai = pd.read_csv(W + "scratch/NA19144.crai", sep="	", header=None, compression="gzip", names=["seq", "start", "span", "cont_off", "slice_off", "slice_size"])
print("crai rows", len(crai), "seq ids", crai.seq.nunique())
# chr10 is the 10th contig (0-based index 9) in GRCh38_full_analysis_set: ids 0..21 -> chr1..22? use rows whose start range matches; infer id by chr10 length ~135.5 Mb
mx = crai.groupby("seq").agg(mn=("start", "min"), mx=("start", "max"), n=("start", "size"), by=("slice_size", "sum"))
cid = int(mx[(mx.mx > 135000000) & (mx.mx < 135600000)].index[0]); print("chr10 CRAM seq id", cid, mx.loc[cid].to_dict())
c10 = crai[crai.seq == cid].reset_index(drop=True); print("chr10 slices", len(c10), "mean slice bytes", int(c10.slice_size.mean()), "mean span kb", round(c10.span.mean() / 1e3, 1))
out = {}
for nm, (s19, e19) in regs.items():
    s38 = lift("10", s19)[1]; e38 = lift("10", e19)[1]; lo, hi = min(s38, e38), max(s38, e38)
    m = (c10.start <= hi) & (c10.start + c10.span >= lo)
    out[nm] = dict(hg38=["chr10", int(lo), int(hi)], n_slices=int(m.sum()), bytes=int(c10.slice_size[m].sum()), mb_per_sample=round(c10.slice_size[m].sum() / 1e6, 3))
    print(nm, out[nm])
json.dump(dict(regions_probe_sample_NA19144=out, chr10_mean_slice_bytes=int(c10.slice_size.mean()), crai_bytes=1388667), open(W + "results/stageW_30x_region_probe.json", "w"), indent=1)
