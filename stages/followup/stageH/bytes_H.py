import numpy as np, struct, gzip, urllib.request, json, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); import fetch_H as FH
raw = urllib.request.urlopen(FH.URL + ".tbi", timeout=120).read(); d = gzip.decompress(raw)
assert d[:4] == b"TBI\x01"; n_ref, = struct.unpack("<i", d[4:8]); l_nm, = struct.unpack("<i", d[32:36]); names = d[36:36 + l_nm].split(b"\x00")[:n_ref]; o = 36 + l_nm
refs = {}
for r in range(n_ref):
    n_bin, = struct.unpack("<i", d[o:o + 4]); o += 4; bins = {}
    for _ in range(n_bin):
        b, nc = struct.unpack("<Ii", d[o:o + 8]); o += 8; bins[b] = [struct.unpack("<QQ", d[o + 16 * k:o + 16 * k + 16]) for k in range(nc)]; o += 16 * nc
    n_intv, = struct.unpack("<i", d[o:o + 4]); o += 4; ioff = np.frombuffer(d[o:o + 8 * n_intv], dtype="<u8"); o += 8 * n_intv
    refs[names[r].decode()] = (bins, ioff)
def reg2bins(beg, end):
    L = [0]; end -= 1
    for sh, off in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681)): L += list(range(off + (beg >> sh), off + (end >> sh) + 1))
    return L
iv = {}
for p, (c, s, e) in FH.PCS.items():
    bins, ioff = refs[c]; mo = ioff[min(s >> 14, len(ioff) - 1)] if len(ioff) else 0
    for b in reg2bins(s, e):
        for cb, ce in bins.get(b, []):
            if ce > mo: iv.setdefault(c, []).append((cb >> 16, (ce >> 16) + 65536))
tot = 0
for c, L in iv.items():
    L.sort(); m = []
    for a, b in L:
        if m and a <= m[-1][1]: m[-1][1] = max(m[-1][1], b)
        else: m.append([a, b])
    tot += sum(b - a for a, b in m)
est = tot + len(FH.PCS) * 1_000_000 + len(raw)
json.dump({"pieces": len(FH.PCS), "chunk_span_bytes": tot, "tbi_bytes": len(raw), "upper_estimate_bytes": est}, open("/workspace/ghost-dna/followup/stageH/results/stageH_bytes_1kg.json", "w"))
print("chunk spans GB %.3f, tbi MB %.1f, upper GB %.3f" % (tot / 1e9, len(raw) / 1e6, est / 1e9))
