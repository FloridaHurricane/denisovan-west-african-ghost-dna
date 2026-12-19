#!/usr/bin/env python3
"""Catalog follow-up check 1: long-read assembly screen (HPRC Release 2 v2.1 + HGSVC3 v1.0) of the deepest
catalog stretches, plus a deCODE pedigree-map recheck of the coldspot pattern.
UNTESTED HYPOTHESIS WORK. Open data only; HTTP byte-range reads; all bytes logged."""
import os, sys, gzip, json, time, threading, urllib.request
import numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L

FU = "/workspace/ghost-dna/catalog/followup/"; SC = FU + "scratch/"; IDX = SC + "idx/"; RES = FU + "results/"
os.makedirs(IDX, exist_ok=True)
L.LOG = FU + "bytes_followup.log"; L.LIMIT = 1_900_000_000
if not os.path.exists(L.LOG):
    L.record(1264866, "decode_stdpopsim_map")

G1K = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
HB = "https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/"
HPRC = {"wave": HB + "hprc-v2.1-mc-grch38.wave.vcf.gz", "raw": HB + "hprc-v2.1-mc-grch38.raw.vcf.gz"}
HGS = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Variant_Calls/1.0/GRCh38/"
HGSVC = {"inv": HGS + "variants_GRCh38_sv_inv_sym_HGSVC2024v1.0.vcf.gz", "sv": HGS + "variants_GRCh38_sv_insdel_alt_HGSVC2024v1.0.vcf.gz"}
META = "https://raw.githubusercontent.com/human-pangenomics/hprc_intermediate_assembly/main/data_tables/sample/hprc_release2_sample_metadata.csv"
B2C = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}
LOCK = threading.Lock()
t0 = time.time()

def get_tbi(name, url):
    fn = IDX + name + ".tbi"
    if not os.path.exists(fn):
        open(fn, "wb").write(gzip.decompress(L.http(url + ".tbi", tag="tbi_" + name)))
    return L.parse_tbi(open(fn, "rb").read())

def fetch_records(url, refs, chrom, beg, end, tag, back=50000):
    v0, lin = L.start_voff(refs, chrom, max(1, beg - back), end)
    if v0 is None: return []
    ei = min((end >> 14) + 1, len(lin) - 1); a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 600000)
    texts = []; first = True; nxt = a; target = est + 70000
    for _ in range(30):
        buf = L.http(url, nxt, target, tag=tag); cons = 0; eof = False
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

def header_samples(url, tag):
    hdr = b""; off = 0
    while True:
        buf = L.http(url, off, off + 262143, tag=tag + "_hdr"); cons = 0
        for i, bs, dd in L.bgzf_iter2(buf):
            cons = i + bs; hdr += dd
        if b"\n#CHROM\t" in hdr or cons == 0 or off > 4_000_000: break
        off += cons
    for l in hdr.decode("utf-8", "replace").split("\n"):
        if l.startswith("#CHROM\t"): return l.split("\t")[9:]
    return []

# ---------- loci ----------
t1 = {json.loads(l)["id"]: json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier1_eval.jsonl")}
t2 = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier2_verified.jsonl")]
ARCH = ("Verified-Denisovan-derived", "Verified-Neanderthal-derived", "Verified-Both-archaic",
        "Denisovan-closer-ancestral/mixed", "Neanderthal-closer-ancestral/mixed")
deep = [r for r in t2 if r["source"] != "CTRL" and not r["segdup"] and r["t_blk_ord_cal_Ma"] >= 4.0 and r["verdict"] in ARCH]
gw1 = [r for r in t1.values() if r["source"] != "CTRL" and not r.get("skip")]
neither = sorted([r for r in gw1 if r["f_blk_ooa"] <= 0.015 and r["d_blk_ord"] >= 28.0 and r["arch_type"] == "Neither/Ghost"],
                 key=lambda r: -r["d_blk_ord"])[:10]
loci = []
for r in sorted(deep, key=lambda r: -r["t_blk_ord_cal_Ma"]):
    loci.append({"id": r["id"], "group": "deep_" + r["verdict"], "ch": r["ch"], "pos0": r["pos0"], "pos1": r["pos1"],
                 "b38": r["b38"], "e38": r["e38"], "age": r["t_blk_ord_cal_Ma"]})
for r in neither:
    loci.append({"id": r["id"], "group": "neither_top10_tier1", "ch": r["ch"], "pos0": r["pos0"], "pos1": r["pos1"],
                 "b38": None, "e38": None, "age": None})
# add MUC7 control if not present
m = [r for r in t2 if r["id"] == "CTRL_MUC7"]
if m:
    loci.append({"id": "CTRL_MUC7", "group": "control_MUC7", "ch": "4", "pos0": m[0]["pos0"], "pos1": m[0]["pos1"],
                 "b38": m[0]["b38"], "e38": m[0]["e38"], "age": m[0]["t_blk_ord_cal_Ma"]})

def ens_map(ch, s, e, lid):
    url = f"https://rest.ensembl.org/map/human/GRCh37/{ch}:{s}..{e}:1/GRCh38"
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    raw = urllib.request.urlopen(req, timeout=45).read(); L.record(len(raw), "ensmap_" + lid)
    mp = [x for x in json.loads(raw).get("mappings", []) if str(x["mapped"]["seq_region_name"]) == str(ch) and x["mapped"].get("strand", 1) == 1]
    if not mp: return None, None, None
    b = max(mp, key=lambda x: x["mapped"]["end"] - x["mapped"]["start"])
    return b["mapped"]["start"], b["mapped"]["end"], b["mapped"]["start"] - b["original"]["start"]

for lo in loci:
    if lo["b38"] is None:
        b, e, off = ens_map(lo["ch"], lo["pos0"], lo["pos1"], lo["id"])
        lo["b38"], lo["e38"], lo["off"] = b, e, off
    else:
        lo["off"] = lo["b38"] - lo["pos0"]
print(f"{len(loci)} loci ({len(deep)} deep archaic-type >=4 Ma, {len(neither)} top neither)", flush=True)

# ---------- 1000G panel ----------
pf = SC + "1kg_panel.txt"
if not os.path.exists(pf): open(pf, "wb").write(L.http(PANEL, tag="panel"))
panel = {}
for line in open(pf):
    f = line.strip().split("\t")
    if len(f) >= 3 and f[0] != "sample": panel[f[0]] = (f[1], f[2])
hdr = header_samples(G1K % "22", "1kg")
afr_cols = np.array([i for i, s in enumerate(hdr) if panel.get(s, ("", ""))[1] == "AFR"])
ooa_cols = np.array([i for i, s in enumerate(hdr) if panel.get(s, ("", ""))[1] in ("EUR", "EAS", "SAS")])
nA, nO = len(afr_cols) * 2, len(ooa_cols) * 2

tbi_1kg = {}
for ch in sorted(set(lo["ch"] for lo in loci), key=int):
    tbi_1kg[ch] = get_tbi("1kg_chr" + ch, G1K % ch)
tbi_h = {k: get_tbi("hprc_" + k, u) for k, u in HPRC.items()}
tbi_g = {k: get_tbi("hgsvc_" + k, u) for k, u in HGSVC.items()}
hprc_samples = header_samples(HPRC["wave"], "hprc_wave")
hgsvc_samples = {k: header_samples(u, "hgsvc_" + k) for k, u in HGSVC.items()}
meta_raw = L.http(META, tag="hprc_meta").decode()
hprc_pop = {}
ml = meta_raw.splitlines(); mh = ml[0].split(",")
for l in ml[1:]:
    f = l.split(",")
    d = dict(zip(mh, f))
    sid = d.get("sample_id") or d.get("Sample") or f[0]
    hprc_pop[sid] = (d.get("Population") or d.get("population") or "", d.get("Superpopulation") or d.get("superpopulation") or "")
print("HPRC samples", len(hprc_samples), "meta cols", mh[:12], "bytes so far %.1f MB" % (L.used() / 1e6), flush=True)

def haps_from(rec_fields, cols):
    g = rec_fields
    out = np.zeros(len(cols) * 2, np.uint8)
    for j, ci in enumerate(cols):
        s = g[ci]; out[2 * j] = 1 if s[0] == "1" else 0; out[2 * j + 1] = 1 if s[2] == "1" else 0
    return out

def diag_sites(lo):
    """Rebuild the Tier-1 minor African cluster (Blk) and pick diagnostic SNPs: Blk>=0.8, ordinary AFR<=0.2."""
    ch, s, e = lo["ch"], lo["pos0"], lo["pos1"]
    recs = fetch_records(G1K % ch, tbi_1kg[ch], ch, s, e, "1kg_" + lo["id"], back=0)
    A, O, pos, ref, alt = [], [], [], [], []
    for f in recs:
        if len(f) < 10 or len(f[3]) != 1 or len(f[4]) != 1: continue
        g = f[9:]
        ah = haps_from(g, afr_cols); oh = haps_from(g, ooa_cols)
        fa, fo = ah.mean(), oh.mean()
        if fa == 0 and fo == 0: continue
        A.append(ah); O.append(oh); pos.append(int(f[1])); ref.append(f[3]); alt.append(f[4])
    A = np.array(A, np.float32); O = np.array(O, np.float32)
    fa = A.mean(1); fo = O.mean(1)
    d = np.where(((fa >= 0.025) & (fo <= 0.01)) | ((fa <= 0.975) & (fo >= 0.99)))[0]
    P = A[d].copy(); flip = (fa[d] <= 0.975) & (fo[d] >= 0.99); P[flip] = 1 - P[flip]
    Pc = P - P.mean(1, keepdims=True)
    u = np.ones(len(d), np.float32)
    for _ in range(12):
        v = Pc.T @ u; nv = np.linalg.norm(v)
        if nv < 1e-8: break
        u = Pc @ v; nu = np.linalg.norm(u)
        if nu < 1e-8: break
        u /= nu
    if u.sum() < 0: u = -u
    core = u > 0.25 * u.max()
    if core.sum() < 10: core = np.ones(len(d), bool)
    score = P[core].mean(0)
    thr = max(0.35, 0.5 * float(np.percentile(score, 99)))
    blk = score >= thr; ordd = score <= 0.15
    pb = A[:, blk].mean(1); po = A[:, ordd].mean(1)
    diag = []
    for k in range(len(pos)):
        if pb[k] >= 0.8 and po[k] <= 0.2: diag.append((pos[k] + lo["off"], alt[k]))
        elif pb[k] <= 0.2 and po[k] >= 0.8: diag.append((pos[k] + lo["off"], ref[k]))
    return diag, int(blk.sum()), float(blk.mean())

def hap_alleles(f, samples):
    """allele index per haplotype for a VCF record; returns list of (hapname, allele_index or -1)."""
    out = []
    for i, s in enumerate(samples):
        gt = f[9 + i].split(":")[0].replace("/", "|").split("|")
        for c, v in enumerate(gt):
            nm = f"{s}#{c + 1}" if len(gt) > 1 else f"{s}#0"
            out.append((nm, -1 if v == "." else int(v)))
    return out

def revcomp(x): return x.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]

def screen(lo):
    diag, nblk, fblk = diag_sites(lo)
    ch = "chr" + lo["ch"]; W0, W1 = lo["b38"] - 20000, lo["e38"] + 20000
    res = {"n_diag": len(diag), "n_blk_1kg": nblk, "f_blk_1kg": round(fblk, 4)}
    wave = fetch_records(HPRC["wave"], tbi_h["wave"], ch, W0, W1, "hprc_wave_" + lo["id"])
    dset = dict(diag)
    names = None; match = {}; called = {}
    for f in wave:
        p = int(f[1])
        if p not in dset: continue
        als = [f[3]] + f[4].split(",")
        if dset[p] not in als: continue
        di = als.index(dset[p])
        ha = hap_alleles(f, hprc_samples)
        if names is None:
            names = [h for h, _ in ha]; match = {h: 0 for h in names}; called = {h: 0 for h in names}
        for h, a in ha:
            if a < 0: continue
            called[h] += 1
            if a == di: match[h] += 1
    names = names or []
    score = {h: (match[h] / called[h] if called[h] else 0) for h in names}
    carr = [h for h in names if called[h] >= max(5, 0.5 * len(diag)) and score[h] >= 0.8]
    nonc = [h for h in names if called[h] >= max(5, 0.5 * len(diag)) and score[h] <= 0.2]
    inter = [h for h in names if h not in carr and h not in nonc]
    res.update({"hprc_n_haps": len(names), "hprc_carriers": carr, "n_carriers": len(carr), "n_noncarriers": len(nonc),
                "n_intermediate": len(inter),
                "carrier_pops": sorted(set(hprc_pop.get(h.split("#")[0], ("?", ""))[0] for h in carr))})
    cs, ns = set(carr), set(nonc)
    # raw graph: reverse-orientation nodes, SVs, missingness
    raw = fetch_records(HPRC["raw"], tbi_h["raw"], ch, lo["b38"], lo["e38"], "hprc_raw_" + lo["id"])
    rev = []; svs = []; miss_c = {h: 0 for h in carr}; miss_n = {h: 0 for h in nonc}
    for f in raw:
        info = dict(x.split("=", 1) if "=" in x else (x, True) for x in f[7].split(";"))
        ha = hap_alleles(f, hprc_samples)
        for h, a in ha:
            if a < 0:
                if h in miss_c: miss_c[h] += 1
                if h in miss_n: miss_n[h] += 1
        at = str(info.get("AT", "")).split(",") if "AT" in info else []
        revidx = [i for i, x in enumerate(at) if "<" in x]
        if revidx:
            rc = sum(1 for h, a in ha if h in cs and a in revidx); rn = sum(1 for h, a in ha if h in ns and a in revidx)
            rev.append({"pos": int(f[1]), "carrier": rc, "noncarrier": rn})
        ref = f[3]; alts = f[4].split(",")
        for ai, al in enumerate(alts, 1):
            if al.startswith("<"):
                c = sum(1 for h, a in ha if h in cs and a == ai); n = sum(1 for h, a in ha if h in ns and a == ai)
                svs.append({"pos": int(f[1]), "type": al, "len": None, "carrier": c, "noncarrier": n}); continue
            diff = len(al) - len(ref)
            if abs(diff) < 50 and max(len(ref), len(al)) < 50: continue
            c = sum(1 for h, a in ha if h in cs and a == ai); n = sum(1 for h, a in ha if h in ns and a == ai)
            if c == 0 and n == 0: continue
            typ = "INS" if diff >= 50 else ("DEL" if diff <= -50 else "SUB/COMPLEX")
            inv_like = False
            if typ == "SUB/COMPLEX" and len(ref) >= 50:
                k = 15; kr = set(ref[j:j + k] for j in range(len(ref) - k + 1)); rc_ = revcomp(ref)
                krc = set(rc_[j:j + k] for j in range(len(rc_) - k + 1)); ka = set(al[j:j + k] for j in range(len(al) - k + 1))
                fo = len(ka & kr) / max(1, len(ka)); ro = len(ka & krc) / max(1, len(ka))
                inv_like = ro > 0.5 and ro > fo + 0.2
            svs.append({"pos": int(f[1]), "type": typ, "len": diff, "carrier": c, "noncarrier": n, "inv_like": inv_like})
    nc, nn = max(1, len(carr)), max(1, len(nonc))
    assoc = [x for x in svs if x["carrier"] / nc >= 0.5 and x["noncarrier"] / nn <= 0.1]
    res.update({"hprc_raw_records_in_locus": len(raw), "reverse_nodes": rev,
                "n_sv_alleles_ge50": len(svs), "sv_carrier_associated": assoc,
                "missing_per_carrier_mean": round(float(np.mean(list(miss_c.values()))), 2) if miss_c else None,
                "missing_per_noncarrier_mean": round(float(np.mean(list(miss_n.values()))), 2) if miss_n else None})
    # HGSVC3 inversion + SV calls overlapping locus +-20 kb (any sample), plus carrier overlap if samples shared
    hg = {}
    for k, u in HGSVC.items():
        recs = fetch_records(u, tbi_g[k], ch, W0, W1, f"hgsvc_{k}_" + lo["id"])
        items = []
        for f in recs:
            info = dict(x.split("=", 1) if "=" in x else (x, True) for x in f[7].split(";"))
            car = []
            for i, s in enumerate(hgsvc_samples[k]):
                gt = f[9 + i].split(":")[0].replace("/", "|").split("|")
                for c, v in enumerate(gt):
                    if v not in (".", "0"): car.append(f"{s}#{c + 1}")
            items.append({"pos": int(f[1]), "type": info.get("SVTYPE", f[4]), "len": info.get("SVLEN", ""), "n_haps": len(car),
                          "carriers_in_hprc_carrier_samples": sum(1 for x in car if x in cs)})
        hg[k] = items
    res["hgsvc3_inv"] = hg["inv"]; res["hgsvc3_sv"] = hg["sv"]
    flags = []
    if any(x["carrier"] > 0 for x in rev): flags.append("reverse_orientation_in_carriers")
    if assoc: flags.append("sv_associated_with_carriers")
    if any(x["carriers_in_hprc_carrier_samples"] > 0 for x in hg["inv"]): flags.append("hgsvc_inversion_in_carriers")
    if len(carr) == 0: flags.append("no_carrier_assembly_found")
    res["flags"] = flags
    out = dict(lo); out.update(res)
    return out

results = []
with ThreadPoolExecutor(max_workers=3) as ex:
    futs = {ex.submit(screen, lo): lo for lo in loci}
    for fu in as_completed(futs):
        lo = futs[fu]
        try:
            r = fu.result(); results.append(r)
            print(f"{r['id']:34s} {r['group']:38s} diag={r['n_diag']:3d} carr={r['n_carriers']:3d} rev={len(r['reverse_nodes'])} "
                  f"sv={r['n_sv_alleles_ge50']} assoc={len(r['sv_carrier_associated'])} hgsvcINV={len(r['hgsvc3_inv'])} "
                  f"hgsvcSV={len(r['hgsvc3_sv'])} missC={r['missing_per_carrier_mean']} flags={r['flags']} | {L.used()/1e6:.1f} MB", flush=True)
        except Exception as e:
            print("ERR", lo["id"], repr(e), flush=True)
json.dump(results, open(RES + "check1_longread.json", "w"), indent=1)
print("done %.0fs, bytes %.2f MB" % (time.time() - t0, L.used() / 1e6))
