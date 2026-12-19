# Exact-byte BCF region reader (UNTESTED-HYPOTHESIS WORK): parses the local .csi, fetches only the BGZF byte ranges of the needed chunks with HTTP range
# requests (bytes logged by elib), trims to the chunk virtual offsets and re-wraps them as a small local BGZF BCF (header + records) for cyvcf2.
# Written because htslib's remote reader read ~3-10x more bytes than the data (stage L first attempt).
import struct, zlib, os, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
def parse_csi(d):
    assert d[:4] == b"CSI\x01"
    min_shift, depth, l_aux = struct.unpack("<iii", d[4:16]); p = 16 + l_aux; n_ref = struct.unpack("<i", d[p:p+4])[0]; p += 4; refs = []
    for _ in range(n_ref):
        nb = struct.unpack("<i", d[p:p+4])[0]; p += 4; bins = {}
        for _ in range(nb):
            b, lo, nc = struct.unpack("<IQi", d[p:p+16]); p += 16
            bins[b] = (lo, [struct.unpack("<QQ", d[p+16*k:p+16*k+16]) for k in range(nc)]); p += 16 * nc
        refs.append(bins)
    return min_shift, depth, refs
def chunks(idx, rid, beg, end):
    ms, dp, refs = idx; bins = refs[rid]
    t0 = ((1 << (dp * 3)) - 1) // 7; bl = list(range(t0 + (beg >> ms), t0 + ((end - 1) >> ms) + 1))   # finest-level bins only: every SNV (span 1) lives there; skips wide coarse-bin chunks
    # minimum offset: loffset of the finest-level bin containing beg (walk up if absent)
    t = ((1 << (dp * 3)) - 1) // 7; b = t + (beg >> ms); minoff = 0
    for lvl in range(dp, -1, -1):
        if b in bins: minoff = bins[b][0]; break
        b = (b - 1) >> 3
    cc = sorted(c for x in bl if x in bins for c in bins[x][1] if c[1] > minoff)
    out = []
    for c in cc:
        if out and (c[0] >> 16) <= (out[-1][1] >> 16) + 65536: out[-1][1] = max(out[-1][1], c[1])
        else: out.append([c[0], c[1]])
    return out
def bgzf_block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15); z = c.compress(data) + c.flush()
    return b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", len(z) + 25) + z + struct.pack("<II", zlib.crc32(data) & 0xffffffff, len(data))
EOFB = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
def header(url, tag):
    buf = L.http(url, 0, 262143, tag=tag + "_hdr"); raw = b"".join(d for _, _, d in L.bgzf_iter2(buf))
    lt = struct.unpack("<I", raw[5:9])[0]; assert raw[:5] == b"BCF\x02\x02" and len(raw) >= 9 + lt, "header longer than 1 MB"
    return raw[:9 + lt]
def fetch(url, idx, rid, beg, end, hdr, out_fn, tag):
    f = open(out_fn, "wb"); n = len(hdr); f.write(bgzf_block(hdr))
    def put(x):
        for k in range(0, len(x), 65280): f.write(bgzf_block(x[k:k + 65280]))
    for a, b in chunks(idx, rid, beg, end):
        s = a >> 16; e = (b >> 16) + 70000; buf = L.http(url, s, e, tag=tag); first = True; got = 0
        for i, bs, dd in L.bgzf_iter2(buf):
            off = s + i
            lo = (a & 0xffff) if off == (a >> 16) else 0
            if off == (b >> 16): x = dd[lo:(b & 0xffff)]; put(x); n += len(x); break
            if off > (b >> 16): break
            x = dd[lo:]; put(x); n += len(x)
        del buf
    f.write(EOFB); f.close(); return n
