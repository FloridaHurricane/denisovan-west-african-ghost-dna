# Stage B/C streaming helpers: copied from ../../checkpoint4/fetch4.py (checkpoint 2/4 http/bgzf/tabix code), with a
# shared byte counter that hard-stops at the B+C budget. UNTESTED-HYPOTHESIS WORK.
import numpy as np, gzip, zlib, struct, subprocess, os, time, fcntl
BASE = "/workspace/ghost-dna/followup/stageB/"
LOG = BASE + "bytes_BC.log"; LIMIT = float(os.environ.get("BC_LIMIT", 4.8e9))
KG = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
VIN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chr%s_mq25_mapab100.vcf.gz"
class BudgetStop(Exception): pass
def used():
    if not os.path.exists(LOG): return 0
    return sum(int(l.split("\t")[0]) for l in open(LOG) if l.strip())
def record(n, tag):
    with open(LOG, "a") as f:
        fcntl.flock(f, fcntl.LOCK_EX); f.write("%d\t%s\tstream\n" % (n, tag)); fcntl.flock(f, fcntl.LOCK_UN)
def http(url, a=None, b=None, tag="x"):
    if a is not None and used() + (b - a + 1) > LIMIT: raise BudgetStop("budget")
    for attempt in range(3):
        cmd = ["curl", "-sSL", "-f", "-m", "300", url]
        if a is not None: cmd[1:1] = ["-r", "%d-%d" % (a, b)]
        p = subprocess.run(cmd, capture_output=True)
        if p.returncode == 0:
            record(len(p.stdout), tag); return p.stdout
        time.sleep(5 * (attempt + 1))
    raise RuntimeError("fetch failed 3x: %s %s" % (url, p.stderr[:200]))
def bgzf_iter2(buf):
    i = 0; n = len(buf)
    while i + 18 <= n:
        if buf[i:i+4] != b"\x1f\x8b\x08\x04": raise RuntimeError("bad bgzf magic")
        xlen = struct.unpack("<H", buf[i+10:i+12])[0]; bs = struct.unpack("<H", buf[i+16:i+18])[0] + 1
        if i + bs > n: return
        yield i, bs, zlib.decompress(buf[i+12+xlen:i+bs-8], -15)
        i += bs
def reg2bins(beg, end, min_shift=14, depth=5):
    end -= 1; bins = []; s = min_shift + depth * 3; t = 0
    for l in range(depth + 1):
        bins += list(range(t + (beg >> s), t + (end >> s) + 1)); s -= 3; t += 1 << (l * 3)
    return bins
def parse_tbi(d):
    n_ref = struct.unpack("<i", d[4:8])[0]; l_nm = struct.unpack("<i", d[32:36])[0]
    names = d[36:36+l_nm].split(b"\x00")[:n_ref]; p = 36 + l_nm; refs = {}
    for r in range(n_ref):
        nb = struct.unpack("<i", d[p:p+4])[0]; p += 4; bins = {}
        for _ in range(nb):
            b, nc = struct.unpack("<Ii", d[p:p+8]); p += 8
            bins[b] = [struct.unpack("<QQ", d[p+16*k:p+16*k+16]) for k in range(nc)]; p += 16 * nc
        ni = struct.unpack("<i", d[p:p+4])[0]; p += 4
        lin = struct.unpack("<%dQ" % ni, d[p:p+8*ni]); p += 8 * ni
        refs[names[r].decode()] = (bins, lin)
    return refs
def last_pos(txt):
    k = txt.rfind(b"\n")
    if k < 0: return -1
    j = txt.rfind(b"\n", 0, k); f = txt[j+1:k].split(b"\t", 2)
    try: return int(f[1])
    except: return -1
def start_voff(refs, ch, beg, end):
    bins, lin = refs[ch]
    minoff = lin[min(beg >> 14, len(lin) - 1)] if lin else 0
    cc = [c for b in reg2bins(beg, end) for c in bins.get(b, []) if c[1] > minoff]
    if not cc: return None, lin
    return max(min(c[0] for c in cc), minoff), lin
def est_bytes(refs, ch, beg, end):
    v0, lin = start_voff(refs, ch, beg, end)
    if v0 is None: return 0
    a = v0 >> 16; e = None
    for x in lin[min((end >> 14) + 1, len(lin) - 1):]:
        if (x >> 16) > a: e = x >> 16; break
    return (e - a + 70000) if e else 1000000
def fetch_until(url, v0, lin, end, tag):
    ei = min((end >> 14) + 1, len(lin) - 1)
    a = v0 >> 16; est = None
    for x in lin[ei:]:
        if (x >> 16) > a: est = x >> 16; break
    if est is None: est = a + 1000000
    est = min(est, a + 3000000)
    texts = []; first = True; nxt = a; target = est + 70000; loops = 0; step = 131072
    while True:
        loops += 1
        buf = http(url, nxt, target, tag); cons = 0; eof = False
        for i, bs, dd in bgzf_iter2(buf):
            cons = i + bs
            if len(dd) == 0: eof = True; break
            if first: dd = dd[v0 & 0xffff:]; first = False
            texts.append(dd)
        if eof or len(buf) < target - nxt + 1 or cons == 0: break
        if last_pos(b"".join(texts[-3:])) > end: break
        if loops >= 60: raise RuntimeError("fetch_until: too many extensions")
        step = min(step * 2, 4194304); nxt = nxt + cons; target = nxt + step
    return b"".join(texts)
