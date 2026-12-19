# Stage Z3 shared helpers (UNTESTED-HYPOTHESIS WORK). Genome-wide widening of Stage U. Reuses stageE/elib (byte-logged HTTP) and stageL2/bcfrange (exact-byte BCF reads); Stage U statistics imported read-only.
import sys, os, gzip, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageZ3/pylib")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import bcfrange as BR
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); import stats_U as ST
Z = "/workspace/ghost-dna/followup/stageZ3/"; SC = Z + "scratch/"
L.BASE = Z; L.LOG = Z + "bytes_Z3.log"; L.LIMIT = float(os.environ.get("Z3_LIMIT", 2.4e9))
os.environ.setdefault("CURL_CA_BUNDLE", "/etc/ssl/certs/ca-certificates.crt")
URL = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
CHROMS = [str(i) for i in range(1, 18)]
def header(ch):
    hf = SC + "idx/hdr%s.bin" % ch
    if not os.path.exists(hf):
        tmp = hf + ".%d" % os.getpid(); open(tmp, "wb").write(BR.header(URL % ch, "gnomad_hdr%s" % ch)); os.replace(tmp, hf)
    h = open(hf, "rb").read(); t = h[9:].split(b"\x00")[0].decode(); names = []
    for l in t.split("\n"):
        if l.startswith("##contig=<ID="): names.append(l[13:].split(",")[0].rstrip(">"))
    return h, names.index("chr" + ch)
def csi(ch):
    fn = SC + "idx/chr%s.csi" % ch
    if not os.path.exists(fn):
        tmp = fn + ".%d" % os.getpid(); open(tmp, "wb").write(L.http(URL % ch + ".csi", tag="csi_chr" + ch)); os.replace(tmp, fn)
    d = open(fn, "rb").read()
    if d[:2] == b"\x1f\x8b": d = gzip.decompress(d)
    return BR.parse_csi(d)
def est_bytes(idx, rid, beg, end):
    return sum(((b >> 16) - (a >> 16)) + 70000 for a, b in BR.chunks(idx, rid, beg, end))
