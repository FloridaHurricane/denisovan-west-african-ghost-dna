#!/usr/bin/env python3
"""GD-74 Task 1: long-read inversion / large-SV check of the 34 Denisovan-looking stretches.
Sources (open): HGSVC3 release 1.0 GRCh38 inversion + SV callsets (assembly-based, 65 samples; EBI 1000G FTP),
HPRC Release 2 Minigraph-Cactus v2.1 raw pangenome VCF (GRCh38; streamed by region).
Coordinates: catalog hg38; liftover verified in liftover_check_34.tsv. UNTESTED HYPOTHESIS WORK. Single-threaded."""
import os, sys, gzip, json, csv, collections
import numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE")
import elib as L
G = "/workspace/ghost-dna/"; O = G + "catalog/hprc_and_abba_baba/"; REF = O + "ref/"; SC = O + "scratch/"
os.makedirs(SC, exist_ok=True)
L.LOG = O + "bytes_downloaded.log"; L.LIMIT = 480e6
HB = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/"
RAW = HB + "hprc-v2.1-mc-grch38.raw.vcf.gz"
FLANK = 20000      # HPRC scan window around each stretch
SEARCH = 300000    # HPRC window used to find the nearest large SV (>=1 kb) / reverse-orientation site

# ---------- byte log of the plain curl downloads made before this script ----------
pre = [("hgsvc3_inv_vcf", 22606), ("hgsvc3_inv_annot", 74693), ("1kg_panel", 55156), ("hprc_release2_sample_metadata", 25939),
       ("hgsvc3_sv_csi_by_pysam", 470642), ("hgsvc3_assembly_manifest", 299), ("hgsvc3_assembly_info", 177240),
       ("hgsvc3_sv_insdel_vcf", 53014672)]
if not os.path.exists(L.LOG):
    for t, n in pre: L.record(n, t)

# ---------- stretches ----------
rows = list(csv.DictReader(open(G + "catalog/superarchaic_overlap/superarchaic_inversions_genes_34.tsv"), delimiter="\t"))
S = [dict(id=r["id"], chrom=r["chrom"], hg19_start=int(r["hg19_start"]), hg19_end=int(r["hg19_end"]),
          hg38_start=int(r["hg38_start"]), hg38_end=int(r["hg38_end"])) for r in rows]
assert len(S) == 34
# exact chr10 Block D interval named in the task (hg19 66,424,408-66,458,668 -> hg38 64,664,651-64,698,911)
BLOCKD = dict(id="chr10_BlockD_exact", chrom="chr10", hg19_start=66424408, hg19_end=66458668, hg38_start=64664651, hg38_end=64698911)

# ---------- populations ----------
hgsvc_pop = {r["sample"]: ("AFR" if r["continental group"] == "YRI" else r["continental group"])
             for r in csv.DictReader(open(REF + "hgsvc3_assembly_info.tsv"), delimiter="\t")}
meta = list(csv.DictReader(open(REF + "hprc_release2_sample_metadata.csv")))
AFR_POPS = {"ACB", "ASW", "ESN", "GWD", "LWK", "MSL", "YRI", "ASL", "MKK"}
hprc_pop = {}
for m in meta:
    ab = m["population_abbreviation"]; desc = m["population_descriptor"]
    hprc_pop[m["sample_id"]] = ab
def is_afr_hprc(sample):
    ab = hprc_pop.get(sample, "")
    return ab in AFR_POPS or "African" in next((m["population_descriptor"] for m in meta if m["sample_id"] == sample), "")

# ---------- HGSVC3 inversions (merged annotation: POS..END) ----------
INV = []
for l in gzip.open(REF + "hgsvc3_inv_annot.tsv.gz", "rt"):
    if l.startswith("ID"): continue
    t = l.rstrip("\n").split("\t")
    haps = t[7].split(",") if t[7] else []
    INV.append(dict(chrom=t[1], start=int(t[2]), end=int(t[3]), id=t[0], n_haps=len(haps),
                    n_afr_haps=sum(1 for h in haps if hgsvc_pop.get(h.rsplit("-h", 1)[0]) == "AFR"), haps=haps))
# ---------- HGSVC3 SVs >= 1 kb ----------
SV = []; hdr = None
for l in gzip.open(REF + "hgsvc3_sv_insdel.vcf.gz", "rt"):
    if l.startswith("##"): continue
    t = l.rstrip("\n").split("\t")
    if l.startswith("#CHROM"): hdr = t[9:]; continue
    info = dict(x.split("=", 1) if "=" in x else (x, True) for x in t[7].split(";"))
    reflen = len(t[3]); altlen = len(t[4]) if not t[4].startswith("<") else 0
    size = max(abs(altlen - reflen), reflen if reflen >= 1000 else 0, altlen if altlen >= 1000 else 0)
    if size < 1000: continue
    car = []
    for i, s in enumerate(hdr):
        gt = t[9 + i].split(":")[0].replace("/", "|").split("|")
        for c, v in enumerate(gt):
            if v not in (".", "0"): car.append("%s#%d" % (s, c + 1))
    end = int(t[1]) + max(reflen, 1) - 1
    SV.append(dict(chrom=t[0], start=int(t[1]), end=end, id=t[2], svtype=info.get("SVTYPE", ""), size=size,
                   n_haps=len(car), n_afr_haps=sum(1 for h in car if hgsvc_pop.get(h.rsplit("#", 1)[0]) == "AFR")))
print("HGSVC3 inversions", len(INV), "SVs>=1kb", len(SV), flush=True)

def ov(a0, a1, b0, b1): return a0 < b1 and b0 < a1   # b is 0-based? use inclusive consistently below
def overlap_bp(s, e, x0, x1):  # stretch [s,e] half-open hg38; feature [x0,x1] inclusive
    return max(0, min(e, x1) - max(s, x0 - 1))
def dist(s, e, x0, x1):
    if overlap_bp(s, e, x0, x1) > 0: return 0
    return max(x0 - e, s - x1, 0) if x0 > e else max(s - x1, 0)

# ---------- HPRC raw graph: streamed regions ----------
tbi_fn = SC + "hprc_raw.vcf.gz.tbi"
if not os.path.exists(tbi_fn):
    open(tbi_fn, "wb").write(gzip.decompress(L.http(RAW + ".tbi", tag="hprc_raw_tbi")))
tbi = L.parse_tbi(open(tbi_fn, "rb").read())
hdr_txt = b""; off = 0
while True:
    buf = L.http(RAW, off, off + 262143, tag="hprc_raw_hdr"); 
    for i, bs, dd in L.bgzf_iter2(buf): hdr_txt += dd
    if b"\n#CHROM\t" in hdr_txt or off > 4_000_000: break
    off += 262144
HS = [l for l in hdr_txt.decode("utf-8", "replace").split("\n") if l.startswith("#CHROM\t")][0].split("\t")[9:]
print("HPRC samples", len(HS), "AFR samples", sum(is_afr_hprc(s) for s in HS), "bytes %.2f MB" % (L.used() / 1e6), flush=True)

def fetch_records(chrom, beg, end, tag, back=20000):
    v0, lin = L.start_voff(tbi, chrom, max(1, beg - back), end)
    if v0 is None: return []
    ei = min((end >> 14) + 1, len(lin) - 1); a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 600000)
    texts = []; first = True; nxt = a; target = est + 70000
    for _ in range(60):
        buf = L.http(RAW, nxt, target, tag=tag); cons = 0; eof = False
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs
            if len(dd) == 0: eof = True; break
            if first: dd = dd[v0 & 0xffff:]; first = False
            texts.append(dd)
        if eof or len(buf) < target - nxt + 1 or cons == 0: break
        if L.last_pos(b"".join(texts[-3:])) > end: break
        nxt += cons; target = nxt + 262144
    out = []
    for line in b"".join(texts).split(b"\n"):
        if not line or line[0] == 35: continue
        f = line.decode("utf-8", "replace").split("\t")
        if len(f) < 8 or f[0] != chrom: continue
        p = int(f[1])
        if p + len(f[3]) - 1 < beg: continue
        if p > end: break
        out.append(f)
    return out

def revcomp(x): return x.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]

def hprc_scan(st, flank):
    ch = st["chrom"]; s = st["hg38_start"]; e = st["hg38_end"]
    recs = fetch_records(ch, max(1, s - flank), e + flank, "hprc_raw_" + st["id"])
    rev = []; big = []
    for f in recs:
        p = int(f[1]); info = dict(x.split("=", 1) if "=" in x else (x, True) for x in f[7].split(";"))
        at = str(info.get("AT", "")).split(",") if "AT" in info else []
        revidx = set(i for i, x in enumerate(at) if "<" in x)
        if revidx:
            car = []; afr = []
            for i, smp in enumerate(HS):
                for c, v in enumerate(f[9 + i].split(":")[0].replace("/", "|").split("|")):
                    if v not in (".",) and int(v) in revidx:
                        car.append("%s#%d" % (smp, c + 1))
                        if is_afr_hprc(smp): afr.append("%s#%d" % (smp, c + 1))
            rev.append(dict(pos=p, n_haps=len(car), n_afr_haps=len(afr), in_stretch=overlap_bp(s, e, p, p) > 0))
        ref = f[3]; rend = p + len(ref) - 1
        for ai, al in enumerate(f[4].split(","), 1):
            if al.startswith("<") or al.startswith("[") or al.startswith("]"): continue
            diff = len(al) - len(ref)
            large = abs(diff) >= 1000 or (len(ref) >= 1000 and len(al) >= 1000)
            if not large: continue
            car = []; afr = []
            for i, smp in enumerate(HS):
                for c, v in enumerate(f[9 + i].split(":")[0].replace("/", "|").split("|")):
                    if v == str(ai):
                        car.append("%s#%d" % (smp, c + 1))
                        if is_afr_hprc(smp): afr.append("%s#%d" % (smp, c + 1))
            if not car: continue
            typ = "INS" if diff >= 1000 else ("DEL" if diff <= -1000 else "SUB/COMPLEX")
            inv_like = False
            if typ == "SUB/COMPLEX":
                k = 15; kr = set(ref[j:j + k] for j in range(len(ref) - k + 1)); rc = revcomp(ref)
                krc = set(rc[j:j + k] for j in range(len(rc) - k + 1)); ka = set(al[j:j + k] for j in range(len(al) - k + 1))
                fo = len(ka & kr) / max(1, len(ka)); ro = len(ka & krc) / max(1, len(ka))
                inv_like = ro > 0.5 and ro > fo + 0.2
            big.append(dict(pos=p, end=rend, type=typ, size=max(abs(diff), min(len(ref), len(al))), n_haps=len(car),
                            n_afr_haps=len(afr), inv_like=inv_like, overlap_bp=overlap_bp(s, e, p, rend)))
    return recs, rev, big

out = []
detail = {}
for st in S + [BLOCKD]:
    ch = st["chrom"]; s = st["hg38_start"]; e = st["hg38_end"]
    inv_same = [x for x in INV if x["chrom"] == ch]
    inv_ov = [x for x in inv_same if overlap_bp(s, e, x["start"], x["end"]) > 0]
    inv_near = min(inv_same, key=lambda x: dist(s, e, x["start"], x["end"])) if inv_same else None
    sv_same = [x for x in SV if x["chrom"] == ch]
    sv_ov = [x for x in sv_same if overlap_bp(s, e, x["start"], x["end"]) > 0]
    sv_near = min(sv_same, key=lambda x: dist(s, e, x["start"], x["end"])) if sv_same else None
    sv_ov_flank = [x for x in sv_same if overlap_bp(s - FLANK, e + FLANK, x["start"], x["end"]) > 0]
    recs, rev, big = hprc_scan(st, SEARCH)
    rev_in = [x for x in rev if x["in_stretch"]]
    rev_fl = [x for x in rev if overlap_bp(s - FLANK, e + FLANK, x["pos"], x["pos"]) > 0]
    big_in = [x for x in big if x["overlap_bp"] > 0]
    big_fl = [x for x in big if overlap_bp(s - FLANK, e + FLANK, x["pos"], x["end"]) > 0]
    def hd(x0, x1): return dist(s, e, x0, x1)
    near_rev = min((hd(x["pos"], x["pos"]) for x in rev), default=None)
    near_big = min((hd(x["pos"], x["end"]) for x in big), default=None)
    row = dict(id=st["id"], chrom=ch, hg19_start=st["hg19_start"], hg19_end=st["hg19_end"], hg38_start=s, hg38_end=e,
               hgsvc3_inv_overlap=len(inv_ov), hgsvc3_inv_overlap_ids=";".join(x["id"] for x in inv_ov),
               hgsvc3_nearest_inv_bp=dist(s, e, inv_near["start"], inv_near["end"]) if inv_near else "",
               hgsvc3_nearest_inv_id=inv_near["id"] if inv_near else "",
               hgsvc3_sv_ge1kb_overlap=len(sv_ov),
               hgsvc3_sv_ge1kb_overlap_desc=";".join("%s:%d-%d:%s:%dbp:%dhaps(%dAFR)" % (x["chrom"], x["start"], x["end"], x["svtype"], x["size"], x["n_haps"], x["n_afr_haps"]) for x in sv_ov),
               hgsvc3_sv_ge1kb_within_20kb=len(sv_ov_flank),
               hgsvc3_nearest_sv_ge1kb_bp=dist(s, e, sv_near["start"], sv_near["end"]) if sv_near else "",
               hgsvc3_nearest_sv_ge1kb_desc=("%s:%d-%d:%s:%dbp:%dhaps(%dAFR)" % (sv_near["chrom"], sv_near["start"], sv_near["end"], sv_near["svtype"], sv_near["size"], sv_near["n_haps"], sv_near["n_afr_haps"])) if sv_near else "",
               hprc_raw_records_in_search_window=len(recs),
               hprc_reverse_sites_in_stretch=len(rev_in), hprc_reverse_sites_within_20kb=len(rev_fl),
               hprc_reverse_haps_in_stretch=sum(x["n_haps"] for x in rev_in), hprc_reverse_afr_haps_in_stretch=sum(x["n_afr_haps"] for x in rev_in),
               hprc_nearest_reverse_site_bp=near_rev if near_rev is not None else ">300kb",
               hprc_sv_ge1kb_overlap=len(big_in), hprc_sv_ge1kb_within_20kb=len(big_fl),
               hprc_sv_ge1kb_overlap_desc=";".join("%d-%d:%s:%dbp:%dhaps(%dAFR)%s" % (x["pos"], x["end"], x["type"], x["size"], x["n_haps"], x["n_afr_haps"], ":inv_like" if x["inv_like"] else "") for x in big_in),
               hprc_sv_ge1kb_within_20kb_desc=";".join("%d-%d:%s:%dbp:%dhaps(%dAFR)%s" % (x["pos"], x["end"], x["type"], x["size"], x["n_haps"], x["n_afr_haps"], ":inv_like" if x["inv_like"] else "") for x in big_fl),
               hprc_nearest_sv_ge1kb_bp=near_big if near_big is not None else ">300kb",
               hprc_inv_like_complex_overlap=sum(1 for x in big_in if x["inv_like"]))
    out.append(row)
    detail[st["id"]] = dict(hprc_reverse_sites=rev, hprc_large_sv=big, hgsvc3_sv_ge1kb_overlap=sv_ov, hgsvc3_inv_overlap=inv_ov)
    print(st["id"], "inv", len(inv_ov), "nearInv", row["hgsvc3_nearest_inv_bp"], "sv1k", len(sv_ov), "nearSV", row["hgsvc3_nearest_sv_ge1kb_bp"],
          "hprcRev", len(rev_in), len(rev_fl), "nearRev", row["hprc_nearest_reverse_site_bp"], "hprcSV", len(big_in), len(big_fl), "nearHprcSV", row["hprc_nearest_sv_ge1kb_bp"],
          "| %.1f MB" % (L.used() / 1e6), flush=True)

with open(O + "task1_longread_sv_inversions_34.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); w.writeheader(); w.writerows(out)
json.dump(dict(hgsvc3_n_inversions=len(INV), hgsvc3_n_sv_ge1kb=len(SV), hprc_samples=len(HS),
               hprc_afr_samples=sum(is_afr_hprc(s) for s in HS), hprc_pop_counts=collections.Counter(hprc_pop.get(s, "?") for s in HS),
               rows=out, detail=detail, bytes_downloaded_so_far=L.used()),
          open(O + "task1_longread_sv_inversions.json", "w"), indent=1, default=str)
print("done bytes %.2f MB" % (L.used() / 1e6))
