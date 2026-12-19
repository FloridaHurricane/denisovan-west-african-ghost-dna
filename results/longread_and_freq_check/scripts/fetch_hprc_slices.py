#!/usr/bin/env python3
"""GD-85 Part A: fetch HPRC Release 2 (Minigraph-Cactus v2.1, GRCh38, phased pgbi VCF) slices of core +/-250 kb around
the 34 Denisovan-looking stretches, using the tabix index so only the needed BGZF byte ranges are downloaded.
Bytes are logged. UNTESTED HYPOTHESIS WORK. Single-threaded."""
import sys, os, gzip, csv, struct, zlib, urllib.request, time
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
O = "/workspace/ghost-dna/catalog/longread_and_freq_check/"; SC = O + "scratch/"
URL = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.pgbi.vcf.gz"
LOG = O + "bytes_downloaded.log"; LIMIT = 480e6
if not os.path.exists(LOG): open(LOG, "w").write("%d\t%s\t%s\n" % (os.path.getsize(SC + "pgbi.tbi"), "hprc_pgbi_tbi", "index"))
def used():
    return sum(int(l.split("\t")[0]) for l in open(LOG)) if os.path.exists(LOG) else 0
def get(a, b, tag):
    if used() + (b - a + 1) > LIMIT: raise SystemExit("budget")
    for t in range(4):
        try:
            req = urllib.request.Request(URL, headers={"Range": "bytes=%d-%d" % (a, b)})
            d = urllib.request.urlopen(req, timeout=120).read(); break
        except Exception as ex:
            print("retry", ex); time.sleep(3)
    open(LOG, "a").write("%d\t%s\t%d-%d\n" % (len(d), tag, a, b)); return d
def bgzf_block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15); z = c.compress(data) + c.flush()
    return b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", len(z) + 25) + z + struct.pack("<II", zlib.crc32(data) & 0xffffffff, len(data))
EOFB = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
tbi = L.parse_tbi(gzip.decompress(open(SC + "pgbi.tbi", "rb").read()))
# header
hdr = b""; off = 0
while b"\n#CHROM\t" not in hdr:
    buf = get(off, off + 524287, "hprc_pgbi_hdr"); hdr += b"".join(d for _, _, d in L.bgzf_iter2(buf)); off += 524288
i = hdr.index(b"\n#CHROM\t"); hdr = hdr[:hdr.index(b"\n", i + 1) + 1]
rows = list(csv.DictReader(open("/workspace/ghost-dna/catalog/traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t"))
F = 250000
for r in rows:
    nm = r["id"]; ch = r["chrom"]; b = int(r["hg38_core_start"]); e = int(r["hg38_core_end"])
    out = SC + "hprc_%s.vcf.gz" % nm
    if os.path.exists(out): continue
    beg = max(1, b - F); end = e + F
    v0, lin = L.start_voff(tbi, ch, beg, end)
    if v0 is None: print(nm, "no data"); continue
    a = v0 >> 16; ei = min((end >> 14) + 1, len(lin) - 1)
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 1000000)
    u0 = used(); txt = b""; nxt = a; target = est + 70000; loops = 0
    while True:
        loops += 1; buf = get(nxt, target, "hprc_" + nm); done = False; last = nxt
        blocks = list(L.bgzf_iter2(buf))
        for i, bs, dd in blocks:
            bo = nxt + i
            if bo < a: continue
            if bo == a: dd = dd[v0 & 0xffff:]
            txt += dd
            last = bo + bs
            k = txt.rfind(b"\n")
            if k > 0:
                j = txt.rfind(b"\n", 0, k); f = txt[j + 1:k].split(b"\t", 2)
                try:
                    if int(f[1]) > end + 1 or f[0].decode() != ch: done = True
                except Exception: pass
        if done or not blocks or loops > 12 or (target - a) > 40_000_000: break
        nxt = last; target = nxt + max(262144, (target - a) // 2)
    # keep header + records in region (with small margin)
    keep = []
    for l in txt.split(b"\n"):
        if not l or l.startswith(b"#"): continue
        f = l.split(b"\t", 2)
        if f[0].decode() == ch and beg - 5000 <= int(f[1]) <= end + 5000: keep.append(l)
    with gzip.open(out, "wb") as fh:
        fh.write(hdr + b"\n".join(keep) + b"\n")
    print(nm, len(keep), "records; %.2f MB; total %.2f MB" % ((used() - u0) / 1e6, used() / 1e6), flush=True)
