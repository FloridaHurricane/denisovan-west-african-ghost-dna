# Byte accounting for the stage G stream: htslib fetched only index-selected BGZF blocks. Estimate transferred bytes from the
# CSI index (union of compressed chunk spans of all queried regions + one 64 KB block per chunk end + 1 MB read-ahead allowance per region).
import numpy as np, struct, gzip, io, urllib.request, json, pysam, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageG"); import fetch_G as F
def reg2bins(beg, end, min_shift, depth):
    bins = []; end -= 1; s = min_shift + depth * 3; t = 0
    for l in range(depth + 1):
        b = t + (beg >> s); e = t + (end >> s); bins += list(range(b, e + 1)); s -= 3; t += 1 << (l * 3)
    return bins
tot = 0; idxbytes = 0; nreg = 0; spans_tot = 0
for ch in sorted(set(F.SITE_CH.tolist()), key=int):
    url = F.URL % ch
    raw = urllib.request.urlopen(url + ".csi", timeout=60).read(); idxbytes += len(raw); d = gzip.decompress(raw)
    assert d[:4] == b"CSI\x01"; min_shift, depth, l_aux = struct.unpack("<iii", d[4:16]); o = 16 + l_aux; n_ref, = struct.unpack("<i", d[o:o + 4]); o += 4
    refs = []
    for r in range(n_ref):
        n_bin, = struct.unpack("<i", d[o:o + 4]); o += 4; bins = {}
        for _ in range(n_bin):
            b, loff, nc = struct.unpack("<IQi", d[o:o + 16]); o += 16; ch_ = [struct.unpack("<QQ", d[o + 16 * k:o + 16 * k + 16]) for k in range(nc)]; o += 16 * nc; bins[b] = (loff, ch_)
        refs.append(bins)
    hdr = pysam.VariantFile(url).header; rid = list(hdr.contigs).index("chr" + ch); bins = refs[rid]
    m = (F.SITE_CH == ch) & (F.H38 > 0); p = np.sort(F.H38[m])
    br = np.nonzero(np.diff(p) > 30000)[0]; st = np.r_[0, br + 1]; en = np.r_[br, len(p) - 1]; iv = []
    for a, b in zip(st, en):
        beg, end = int(p[a]) - 1, int(p[b]); nreg += 1
        lb = reg2bins(beg, beg + 1, min_shift, depth)[::-1]; minoff = next((bins[bb][0] for bb in lb if bb in bins), 0)
        cs = [c for bb in reg2bins(beg, end, min_shift, depth) if bb in bins for c in bins[bb][1] if c[1] > minoff]
        iv += [(c[0] >> 16, (c[1] >> 16) + 65536) for c in cs]
    iv.sort(); merged = []
    for a, b in iv:
        if merged and a <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], b)
        else: merged.append([a, b])
    s = sum(b - a for a, b in merged); spans_tot += s; print(ch, "regions", len(st), "span MB %.1f" % (s / 1e6), flush=True)
est = spans_tot + nreg * 1_000_000 + idxbytes
json.dump({"regions": nreg, "index_chunk_span_bytes": spans_tot, "csi_bytes": idxbytes, "readahead_allowance_bytes": nreg * 1_000_000, "estimate_upper_bytes": est}, open("/workspace/ghost-dna/followup/stageG/results/stageG_bytes_estimate.json", "w"), indent=1)
print("regions", nreg, "chunk spans GB %.3f" % (spans_tot / 1e9), "upper estimate GB %.3f" % (est / 1e9))
