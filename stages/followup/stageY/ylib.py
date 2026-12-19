# Stage Y shared code (UNTESTED-HYPOTHESIS WORK). Phased 1000G+HGDP haplotypes (gnomAD HGDP+1KG v3.1.2 phased v2 BCFs, GRCh38; Koenig et al. 2024; HGDP: Bergstrom et al. 2020)
# plus Altai Denisovan and Vindija 33.19 Neanderthal genotypes (Pruefer et al. 2014/2017, hg19, MPI-EVA), lifted with the UCSC hg19->hg38 chain. All bytes logged to bytes_Y.log.
import sys, os, gzip, json, struct, numpy as np
os.environ.setdefault("CURL_CA_BUNDLE", "/etc/ssl/certs/ca-certificates.crt")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import bcfrange as BR
Y = "/workspace/ghost-dna/followup/stageY/"; SC = Y + "scratch/"; L.LOG = Y + "bytes_Y.log"; L.LIMIT = float(os.environ.get("Y_LIMIT", 0.26e9))
os.makedirs(SC + "idx", exist_ok=True); os.makedirs(SC + "reg", exist_ok=True)
GN = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
ARCH = {"den": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz", "vin": L.VIN}
def chain_blocks(fn):
    B = {}; cid = 0
    with gzip.open(fn, "rt") as f:
        cur = None
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain": cur = (t[2], t[7], t[9], t[4]); tp, qp = int(t[5]), int(t[10]); continue
            sz = int(t[0])
            if cur[2] == "+" and cur[3] == "+" and cur[0] == cur[1]: B.setdefault(cur[0], []).append((tp, qp, sz))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return {k: np.array(sorted(v, key=lambda x: x[1]), np.int64) for k, v in B.items()}
CHAIN = None
def chain():
    global CHAIN
    if CHAIN is None: CHAIN = chain_blocks(SC + "chain.gz")
    return CHAIN
def hdr(ch):
    hf = SC + "idx/hdr%s.bin" % ch
    if not os.path.exists(hf): open(hf, "wb").write(BR.header(GN % ch, "gnomad_hdr" + ch))
    h = open(hf, "rb").read(); t = h[9:].split(b"\x00")[0].decode(); names = [l[13:].split(",")[0].rstrip(">") for l in t.split("\n") if l.startswith("##contig=<ID=")]
    return h, names.index("chr" + ch)
def csi(ch):
    fn = SC + "idx/gn%s.csi" % ch
    if not os.path.exists(fn): open(fn, "wb").write(L.http(GN % ch + ".csi", tag="gnomad_csi" + ch))
    d = open(fn, "rb").read()
    if d[:2] == b"\x1f\x8b": d = gzip.decompress(d)
    return BR.parse_csi(d)
def tbi(tag, ch):
    fn = SC + "idx/%s%s.tbi" % (tag, ch)
    if not os.path.exists(fn): open(fn, "wb").write(gzip.decompress(L.http(ARCH[tag] % ch + ".tbi", tag="index_%s%s" % (tag, ch))))
    return L.parse_tbi(open(fn, "rb").read())
def hg19_span(ch, b38, e38):
    b = chain()["chr" + ch]; m = (b[:, 1] < e38) & (b[:, 1] + b[:, 2] > b38); bb = b[m]
    off = bb[:, 0] - bb[:, 1]; w = bb[:, 2].astype(float); o = np.argsort(off); cw = np.cumsum(w[o]); med = off[o][np.searchsorted(cw, cw[-1] / 2)]
    bb = bb[np.abs(off - med) < 200000]
    lo = bb[:, 0] + np.maximum(0, b38 - bb[:, 1]); hi = bb[:, 0] + np.minimum(bb[:, 2], e38 - bb[:, 1]); s19 = int(lo.min()); e19 = int(hi.max())
    assert e19 - s19 < 3 * (e38 - b38) + 50000, "hg19 span too large: %d" % (e19 - s19)
    return s19, e19, bb
def est(ch, b38, e38):
    ix = csi(ch); h, rid = hdr(ch); g = sum(((b >> 16) - (a >> 16)) + 70000 for a, b in BR.chunks(ix, rid, b38, e38))
    s19, e19, _ = hg19_span(ch, b38, e38); out = {"gnomad": g}
    for t in ARCH: out[t] = L.est_bytes(tbi(t, ch), ch, s19, e19)
    return out
def fetch_exact(url, v0, lin, end, tag):
    # exact-range reader: one request from the start block to the tile index entry after 'end' (+70 kb for the last BGZF block); extends only if the last record is still before 'end'
    ei = min((end >> 14) + 1, len(lin) - 1); a = v0 >> 16; est = None
    for x in lin[ei:]:
        if (x >> 16) > a: est = x >> 16; break
    if est is None: est = a + 600000
    texts = []; first = True; nxt = a; target = est + 70000; loops = 0
    while True:
        loops += 1; buf = L.http(url, nxt, target, tag); cons = 0; eof = False
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs
            if len(dd) == 0: eof = True; break
            if first: dd = dd[v0 & 0xffff:]; first = False
            texts.append(dd)
        if eof or len(buf) < target - nxt + 1 or cons == 0: break
        if L.last_pos(b"".join(texts[-3:])) > end: break
        if loops >= 20: raise RuntimeError("fetch_exact: too many extensions")
        nxt = nxt + cons; target = nxt + 262144
    return b"".join(texts)
def stream(U, refs, ch, beg, end, tag):
    v0, lin = L.start_voff(refs, ch, beg, end)
    if v0 is None: return []
    out = []
    for l in fetch_exact(U % ch, v0, lin, end, tag).split(b"\n"):
        f = l.split(b"\t", 9)
        if len(f) < 10: continue
        try: p = int(f[1])
        except: continue
        if p <= beg: continue
        if p > end: break
        out.append((p, f))
    return out
def fetch_locus(name, ch, b38, e38, archaic=True):
    fn = SC + "reg/%s.npz" % name
    if os.path.exists(fn): return fn, "exists"
    import pysam
    if L.used() > L.LIMIT: return fn, "BUDGET"
    h, rid = hdr(ch); ix = csi(ch); tmp = SC + "tmp_%s.bcf" % name
    BR.fetch(GN % ch, ix, rid, b38, e38, h, tmp, "gnomad_" + name)
    vf = pysam.VariantFile(tmp); samples = list(vf.header.samples); ns = len(samples)
    pos = []; ref = []; alt = []; H = []
    for rec in vf:
        if rec.pos < b38 or rec.pos > e38 or len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        gts = [s["GT"] for s in rec.samples.values()]
        hh = np.array(gts, dtype=np.int16)
        if hh.shape != (ns, 2) or hh.min() < 0 or hh.max() > 1: continue
        pos.append(rec.pos); ref.append(rec.ref); alt.append(rec.alts[0]); H.append(np.packbits(hh.reshape(-1).astype(np.uint8)))
    vf.close(); os.remove(tmp)
    pos = np.array(pos, np.int64); b = hg19_span(ch, b38, e38)[2] if archaic else chain()["chr" + ch]; b = b[np.argsort(b[:, 1])]; p19 = np.full(len(pos), -1, np.int64)
    for i, p in enumerate(pos):
        q0 = p - 1; j = np.searchsorted(b[:, 1], q0, "right") - 1
        if j >= 0 and q0 < b[j, 1] + b[j, 2]: p19[i] = b[j, 0] + q0 - b[j, 1] + 1
    s19, e19 = (hg19_span(ch, b38, e38)[:2] if archaic else (0, 0)); R = dict(pos=pos, pos19=p19, ref=np.array(ref), alt=np.array(alt), H=np.array(H, np.uint8), nhap=2 * ns, b38=b38, e38=e38, ch=ch, s19=s19, e19=e19)
    where = {int(p): i for i, p in enumerate(p19) if p > 0}; msg = []
    for t in (ARCH if archaic else []):
        a = np.full(len(pos), -1, np.int8); gq = np.full(len(pos), -1, np.float32); nrec = 0
        for p, f in stream(ARCH[t], tbi(t, ch), ch, s19, e19, "%s_%s" % (t, name)):
            d = dict(zip(f[8].split(b":"), f[9].split(b":"))); gt = d.get(b"GT", b".").decode()
            if "." in gt: continue
            nrec += 1; i = where.get(p)
            if i is None: continue
            als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
            try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
            except: continue
            if any(x not in (ref[i], alt[i]) for x in gg): continue
            a[i] = sum(x == alt[i] for x in gg)
            try: gq[i] = float(d.get(b"GQ", b"-1"))
            except: pass
        R[t] = a; R[t + "_gq"] = gq; msg.append("%s %d/%d" % (t, int((a >= 0).sum()), len(pos)))
    np.savez_compressed(fn, **R); json.dump(samples, open(SC + "reg/samples.json", "w")) if not os.path.exists(SC + "reg/samples.json") else None
    return fn, "ok %d sites; %s" % (len(pos), "; ".join(msg))
