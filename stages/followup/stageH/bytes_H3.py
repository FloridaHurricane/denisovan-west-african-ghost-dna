# Byte estimate for the stage H3 haplotype stream (CSI-index chunk spans for the fetched hg38 piece spans + 1 MB read-ahead allowance per piece)
import numpy as np, struct, gzip, urllib.request, json, sys, pysam
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); import hap_H3 as HH
def reg2bins(beg, end, min_shift, depth):
    bins = []; end -= 1; s = min_shift + depth * 3; t = 0
    for l in range(depth + 1):
        b = t + (beg >> s); e = t + (end >> s); bins += list(range(b, e + 1)); s -= 3; t += 1 << (l * 3)
    return bins
chain19 = {}; cur = None
with gzip.open(HH.SC + "hg19ToHg38.over.chain.gz", "rt") as fh:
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
    return -1 if i < 0 else int(b[i, 1] + min(p0 - b[i, 0], b[i, 2] - 1))
tot = 0; nreg = 0; idxb = 0
for ch in sorted(set(v[0] for v in HH.PCS.values()), key=int):
    url = HH.URL % ch; raw = urllib.request.urlopen(url + ".csi", timeout=60).read(); idxb += len(raw); d = gzip.decompress(raw)
    min_shift, depth, l_aux = struct.unpack("<iii", d[4:16]); o = 16 + l_aux; n_ref, = struct.unpack("<i", d[o:o + 4]); o += 4; refs = []
    for r in range(n_ref):
        n_bin, = struct.unpack("<i", d[o:o + 4]); o += 4; bins = {}
        for _ in range(n_bin):
            b, loff, nc = struct.unpack("<IQi", d[o:o + 16]); o += 16; ch_ = [struct.unpack("<QQ", d[o + 16 * k:o + 16 * k + 16]) for k in range(nc)]; o += 16 * nc; bins[b] = (loff, ch_)
        refs.append(bins)
    rid = list(pysam.VariantFile(url).header.contigs).index("chr" + ch); bins = refs[rid]; iv = []
    for p, (c, s, e) in HH.PCS.items():
        if c != ch: continue
        lo, hi = l19(c, s), l19(c, e - 1) + 1
        if lo < 0 or not (0 < hi - lo < 3 * (e - s)): continue
        nreg += 1; lb = reg2bins(lo, lo + 1, min_shift, depth)[::-1]; minoff = next((bins[bb][0] for bb in lb if bb in bins), 0)
        iv += [(c_[0] >> 16, (c_[1] >> 16) + 65536) for bb in reg2bins(lo, hi, min_shift, depth) if bb in bins for c_ in bins[bb][1] if c_[1] > minoff]
    iv.sort(); m = []
    for a, b in iv:
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    tot += sum(b - a for a, b in m)
est = tot + nreg * 1_000_000 + idxb
json.dump({"pieces": nreg, "chunk_span_bytes": tot, "csi_bytes": idxb, "upper_estimate_bytes": est}, open(HH.H + "results/stageH3_bytes_haps.json", "w"))
print("pieces", nreg, "chunk spans GB %.3f upper GB %.3f" % (tot / 1e9, est / 1e9))
