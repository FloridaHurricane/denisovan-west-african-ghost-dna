"""Remote BAM region reader using HTTP range requests, with exact byte counting.
Only ranged requests are ever sent (never the whole file). Several ranges are batched into one multi-range request
(multipart/byteranges response) to cut round trips. Reuses BAI helpers from /workspace/ghost-dna/ancient."""
import sys, struct, zlib, subprocess, time, re
sys.path.insert(0, "/workspace/ghost-dna/ancient")
import common as C

def _curl(url, rangespec):
    for attempt in range(4):
        p = subprocess.run(["curl", "-sS", "-L", "-f", "-m", "900", "-D", "-", "-r", rangespec, url], capture_output=True)
        if p.returncode == 0:
            return p.stdout
        time.sleep(4 * (attempt + 1))
    raise RuntimeError("range fetch failed: %s %s %s" % (url, rangespec[:100], p.stderr[:200]))

def get_ranges(url, ranges, log, tag):
    """ranges: list of (a, b) inclusive byte ranges. Returns dict (a,b) -> bytes."""
    spec = ",".join("%d-%d" % (a, b) for a, b in ranges)
    raw = _curl(url, spec)
    with open(log, "a") as f:
        f.write("%d\t%s\t%s\t%d ranges\n" % (len(raw), url, tag, len(ranges)))
    hdr, body = raw.split(b"\r\n\r\n", 1)
    while body.startswith(b"HTTP/"):
        hdr, body = body.split(b"\r\n\r\n", 1)
    status = hdr.split(b"\r\n")[0]
    if len(ranges) == 1:
        if b" 206" not in status: raise RuntimeError("expected 206, got %s" % status)
        a, b = ranges[0]
        return {(a, b): body[:b - a + 1]}
    m = re.search(rb"boundary=(\S+)", hdr)
    if not m: raise RuntimeError("no multipart boundary: %s" % hdr[:300])
    bnd = b"--" + m.group(1).strip(b'"')
    out = {}
    pos = body.find(bnd)
    while pos >= 0:
        pos += len(bnd)
        if body[pos:pos+2] == b"--": break
        if body[pos:pos+2] == b"\r\n": pos += 2
        h_end = body.index(b"\r\n\r\n", pos)
        ph = body[pos:h_end]; ds = h_end + 4
        mm = re.search(rb"bytes (\d+)-(\d+)/", ph)
        a, b = int(mm.group(1)), int(mm.group(2))
        L = b - a + 1
        out[(a, b)] = body[ds:ds+L]
        pos = body.find(bnd, ds + L)
    if len(out) != len(set(ranges)): raise RuntimeError("multipart parts %d != ranges %d" % (len(out), len(set(ranges))))
    return out

def bgzf_blocks(buf, base=0):
    i = 0; n = len(buf)
    while i + 18 <= n:
        if buf[i:i+4] != b"\x1f\x8b\x08\x04": raise RuntimeError("bad bgzf magic at %d" % i)
        xlen = struct.unpack("<H", buf[i+10:i+12])[0]; bs = struct.unpack("<H", buf[i+16:i+18])[0] + 1
        if i + bs > n: return
        yield base + i, bs, zlib.decompress(buf[i+12+xlen:i+bs-8], -15)
        i += bs

def read_header(url, log, tag):
    names_raw = get_ranges(url, [(0, 262143)], log, tag + "_header")[(0, 262143)]
    txt = b"".join(d for _, _, d in bgzf_blocks(names_raw))
    assert txt[:4] == b"BAM\x01"
    l_text = struct.unpack("<i", txt[4:8])[0]; p = 8 + l_text
    n_ref = struct.unpack("<i", txt[p:p+4])[0]; p += 4
    names = []
    for _ in range(n_ref):
        ln = struct.unpack("<i", txt[p:p+4])[0]; names.append(txt[p+4:p+4+ln-1].decode()); p += 4 + ln + 4
    return names

def region_chunks(refs, ri, beg, end):
    bins, lin = refs[ri]
    cs = C.chunks_for(bins, lin, beg, end)
    iv = []
    for a, b in cs:
        fa, fb = a >> 16, (b >> 16) + 65535   # include block holding chunk end
        iv.append([fa, fb, a])
    iv.sort()
    merged = []
    for fa, fb, a in iv:
        if merged and fa <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], fb)
        else:
            merged.append([fa, fb, a])
    return merged  # [file_start, file_end_inclusive, virtual_start_of_first_chunk]

def decode_chunk(buf, fa, vstart):
    parts = []; first = True
    for off, bs, d in bgzf_blocks(buf, fa):
        if first:
            if off == (vstart >> 16): d = d[vstart & 0xffff:]
            first = False
        parts.append(d)
    return b"".join(parts)
