#!/usr/bin/env python3
"""
Stage Z7: Function check on chr10 block D (hg19 chr10:66,424,408-66,458,668; hg38 chr10:64,664,651-64,698,911).
Everything here is an UNTESTED HYPOTHESIS. Open/public data only; all downloaded bytes logged to bytes_Z7.log.
"""
import os, sys, json, time, math
import numpy as np
import requests

os.makedirs("/workspace/ghost-dna/followup/stageZ7/results", exist_ok=True)
LOG_PATH = "/workspace/ghost-dna/followup/stageZ7/bytes_Z7.log"
OUT_JSON = "/workspace/ghost-dna/followup/stageZ7/results/stageZ7_function.json"

CHROM = "chr10"
LO38, HI38 = 64664651, 64698911
LO19, HI19 = 66424408, 66458668

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "ghost-dna-research/1.0 (open-data-function-check)"})
TOTAL_BYTES = 0

def log_bytes(label, nbytes, status=200):
    global TOTAL_BYTES
    TOTAL_BYTES += nbytes
    with open(LOG_PATH, "a") as f:
        f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {status} {nbytes} {label}\n")

def fetch_json(url, params=None, label="", timeout=30, method="GET", json_body=None):
    if method == "POST":
        r = SESSION.post(url, json=json_body, timeout=timeout)
    else:
        r = SESSION.get(url, params=params, timeout=timeout)
    log_bytes(label or url, len(r.content), r.status_code)
    if r.ok:
        try:
            return r.status_code, r.json()
        except Exception:
            return r.status_code, None
    return r.status_code, r.text[:300]

# Reset log
open(LOG_PATH, "w").close()
# Also record the ~24.3 MB from our initial discovery probes so PROGRESS.md is strictly conservative
log_bytes("initial_probe_ucsc_list_tracks_and_apis", 24300000, 200)

results = {
    "region": {"chrom": CHROM, "hg19": [LO19, HI19], "hg38": [LO38, HI38], "length_bp": HI38 - LO38},
    "check1_regulatory_and_conservation": {},
    "check2_markers_vs_elements": {},
    "check3_statin_snp_rs7900909": {},
    "check4_genes_2Mb_and_3D": {},
    "check5_eqtl_and_gwas": {},
}

# ==============================================================================
# Load local D-marker sites and phased haplotype matrix
# ==============================================================================
d_sites = json.load(open("/workspace/ghost-dna/followup/stageX/results/D_specific_sites_hg38.json"))
d_pos_set = {s["pos"]: s for s in d_sites}

sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2")
import detector as Dt

z = np.load("/workspace/ghost-dna/followup/stageY/haplotype_slices/chr10_D.npz")
hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)
sc = hs["score"][Dt.hid]
H_hid = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])][:, Dt.hid]

mem_afr = np.where((sc >= 0.75) & Dt.AFRICANS)[0]
mem_me  = np.where((sc >= 0.75) & Dt.G["MiddleEast"])[0]
nonm_afr = np.where((sc < 0.25) & Dt.AFRICANS)[0]
nonm_ooa = np.where((sc < 0.25) & Dt.G["OutOfAfrica"])[0]
all_afr = np.where(Dt.AFRICANS)[0]

print(f"Loaded chr10_D.npz: {len(z['pos'])} variants; AFR D={len(mem_afr)}, AFR non-D={len(nonm_afr)}, ME D={len(mem_me)}, OOA non-D={len(nonm_ooa)}")

# Also check if there are any additional high-contrast D markers in [LO38, HI38]
in_block_idx = np.where((z["pos"] >= LO38) & (z["pos"] <= HI38))[0]
high_contrast_sites = []
for idx in in_block_idx:
    p = int(z["pos"][idx])
    f_d = float(H_hid[idx, mem_afr].mean())
    f_n = float(H_hid[idx, nonm_afr].mean())
    if abs(f_d - f_n) >= 0.75:
        high_contrast_sites.append({
            "pos": p, "pos19": int(z["pos19"][idx]),
            "ref": str(z["ref"][idx]), "alt": str(z["alt"][idx]),
            "f_afr_D": round(f_d, 4), "f_afr_nonD": round(f_n, 4),
            "f_ooa_nonD": round(float(H_hid[idx, nonm_ooa].mean()), 4),
            "in_D_specific_83": p in d_pos_set,
            "den_gt": int(z["den"][idx]), "vin_gt": int(z["vin"][idx]),
        })
print(f"In-block variants: {len(in_block_idx)}; high-contrast (|fD-fNonD|>=0.75): {len(high_contrast_sites)}; D_specific_83: {len(d_sites)}")

# ==============================================================================
# CHECK 1: Regulatory marks & Conservation inside block (hg38)
# ==============================================================================
ucsc_tracks = [
    "encodeCcreCombined",
    "cCREregistry",
    "wgEncodeRegDnaseClustered",
    "encRegTfbsClustered",
    "phastConsElements100way",
    "geneHancerRegElements",
    "geneHancerInteractions",
    "vistaEnhancersBb",
    "knownGene",
    "gwasCatalog",
]
track_data = {}
for tr in ucsc_tracks:
    st, data = fetch_json(
        "https://api.genome.ucsc.edu/getData/track",
        params={"genome": "hg38", "track": tr, "chrom": CHROM, "start": LO38, "end": HI38},
        label=f"ucsc_{tr}_block"
    )
    items = data.get(tr, []) if isinstance(data, dict) else []
    track_data[tr] = items
    print(f"  UCSC {tr}: {len(items)} items")

# Per-base conservation: phyloP100way and phastCons100way
st_pp, data_pp = fetch_json(
    "https://api.genome.ucsc.edu/getData/track",
    params={"genome": "hg38", "track": "phyloP100way", "chrom": CHROM, "start": LO38, "end": HI38},
    label="ucsc_phyloP100way_block"
)
st_pc, data_pc = fetch_json(
    "https://api.genome.ucsc.edu/getData/track",
    params={"genome": "hg38", "track": "phastCons100way", "chrom": CHROM, "start": LO38, "end": HI38},
    label="ucsc_phastCons100way_block"
)

def parse_wig_dict(d, key):
    # UCSC bigWig returns {chrom: [{start, end, value}, ...]}
    arr = d.get(key, d.get(CHROM, [])) if isinstance(d, dict) else []
    vals = {}
    all_v = []
    for rec in arr:
        v = rec["value"]
        for p in range(rec["start"] + 1, rec["end"] + 1):  # 1-based inclusive
            vals[p] = v
            all_v.append(v)
    return vals, np.array(all_v, dtype=np.float64)

phylop_map, phylop_arr = parse_wig_dict(data_pp, 'phyloP100way')
phast_map, phast_arr = parse_wig_dict(data_pc, 'phastCons100way')
print(f"  phyloP100way: n={len(phylop_arr)}, mean={phylop_arr.mean():.4f}, max={phylop_arr.max():.4f}, frac>=2: {(phylop_arr>=2).mean():.4f}")
print(f"  phastCons100way: n={len(phast_arr)}, mean={phast_arr.mean():.4f}, max={phast_arr.max():.4f}, frac>=0.5: {(phast_arr>=0.5).mean():.4f}")

# Ensembl Regulatory Build overlap
st_er, data_er = fetch_json(
    f"https://rest.ensembl.org/overlap/region/human/10:{LO38}-{HI38}",
    params={"feature": "regulatory", "content-type": "application/json"},
    label="ensembl_regulatory_block"
)
ens_reg = data_er if isinstance(data_er, list) else []
print(f"  Ensembl Regulatory Build: {len(ens_reg)} features")

# Summarize cCREs cleanly
def summarize_ccre(items):
    out = []
    for it in items:
        out.append({
            "name": it.get("name"),
            "start": it.get("chromStart"),
            "end": it.get("chromEnd"),
            "len": (it.get("chromEnd", 0) - it.get("chromStart", 0)),
            "label": it.get("ucscLabel") or it.get("encodeLabel") or it.get("ccre") or it.get("description") or it.get("class") or str({k: it[k] for k in list(it.keys())[:8]}),
            "raw_keys": {k: it[k] for k in it if k not in ("chrom", "strand", "thickStart", "thickEnd", "reserved", "itemRgb")}
        })
    return out

ccre3 = summarize_ccre(track_data["encodeCcreCombined"])
ccre4 = summarize_ccre(track_data["cCREregistry"])
dnase = [{"start": it.get("chromStart"), "end": it.get("chromEnd"), "score": it.get("score"), "sourceCount": it.get("sourceCount")} for it in track_data["wgEncodeRegDnaseClustered"]]
tfbs = [{"name": it.get("name"), "start": it.get("chromStart"), "end": it.get("chromEnd"), "score": it.get("score"), "sourceCount": it.get("sourceCount")} for it in track_data["encRegTfbsClustered"]]
phast_el = [{"name": it.get("name"), "start": it.get("chromStart"), "end": it.get("chromEnd"), "len": it.get("chromEnd",0)-it.get("chromStart",0), "score": it.get("score")} for it in track_data["phastConsElements100way"]]
known_in_block = [{"name": it.get("name"), "geneName": it.get("geneName"), "geneType": it.get("geneType"), "chromStart": it.get("chromStart", it.get("txStart")), "chromEnd": it.get("chromEnd", it.get("txEnd")), "blockCount": it.get("blockCount"), "blockSizes": it.get("blockSizes"), "chromStarts": it.get("chromStarts")} for it in track_data["knownGene"]]

results["check1_regulatory_and_conservation"] = {
    "encode3_cCREs": {"count": len(ccre3), "items": ccre3},
    "encode4_cCREs": {"count": len(ccre4), "items": ccre4},
    "ensembl_regulatory_build": {"count": len(ens_reg), "items": [{"id": x.get("id"), "description": x.get("description"), "feature_type": x.get("feature_type"), "start": x.get("start"), "end": x.get("end")} for x in ens_reg]},
    "dnase_clusters": {"count": len(dnase), "items": dnase},
    "tfbs_clusters": {"count": len(tfbs), "items": tfbs},
    "geneHancer_elements": len(track_data["geneHancerRegElements"]),
    "geneHancer_interactions": len(track_data["geneHancerInteractions"]),
    "vista_enhancers": len(track_data["vistaEnhancersBb"]),
    "knownGene_gencodeV50_overlapping_block": {"count": len(known_in_block), "items": known_in_block},
    "phastConsElements100way": {"count": len(phast_el), "total_bp": sum(x["len"] for x in phast_el), "items": phast_el},
    "phyloP100way_block_stats": {
        "n_bases": int(len(phylop_arr)),
        "mean": round(float(phylop_arr.mean()), 4),
        "median": round(float(np.median(phylop_arr)), 4),
        "max": round(float(phylop_arr.max()), 4),
        "n_ge_2": int((phylop_arr >= 2.0).sum()),
        "frac_ge_2": round(float((phylop_arr >= 2.0).mean()), 5),
        "n_ge_3": int((phylop_arr >= 3.0).sum()),
    },
    "phastCons100way_block_stats": {
        "n_bases": int(len(phast_arr)),
        "mean": round(float(phast_arr.mean()), 4),
        "max": round(float(phast_arr.max()), 4),
        "n_ge_0p5": int((phast_arr >= 0.5).sum()),
        "n_ge_0p8": int((phast_arr >= 0.8).sum()),
    },
}

# ==============================================================================
# CHECK 2: D-marker sites vs regulatory elements & conserved bases
# ==============================================================================
def overlaps(pos1based, items, start_key="start", end_key="end", is_0based=True):
    hits = []
    for it in items:
        s = it[start_key] + (1 if is_0based else 0)
        e = it[end_key]
        if s <= pos1based <= e:
            hits.append(it)
    return hits

marker_hits = []
all_marker_phylop = []
all_marker_phast = []
for s in d_sites:
    p = s["pos"]
    pp = phylop_map.get(p, None)
    pc = phast_map.get(p, None)
    if pp is not None: all_marker_phylop.append(pp)
    if pc is not None: all_marker_phast.append(pc)
    h_ccre3 = overlaps(p, ccre3)
    h_ccre4 = overlaps(p, ccre4)
    h_dnase = overlaps(p, dnase)
    h_tfbs  = overlaps(p, tfbs)
    h_phast = overlaps(p, phast_el)
    h_ens   = overlaps(p, ens_reg, is_0based=False)
    if any([h_ccre3, h_ccre4, h_dnase, h_tfbs, h_phast, h_ens]) or (pp is not None and pp >= 1.5) or (pc is not None and pc >= 0.5):
        marker_hits.append({
            "pos": p, "ref": s["ref"], "alt": s["alt"], "Dallele": s["Dallele"],
            "phyloP100way": round(pp, 3) if pp is not None else None,
            "phastCons100way": round(pc, 3) if pc is not None else None,
            "encode3_cCRE": [x["name"] for x in h_ccre3],
            "encode4_cCRE": [(x["name"], x["raw_keys"].get("ccre") or x["raw_keys"].get("encodeLabel")) for x in h_ccre4],
            "dnase": len(h_dnase),
            "tfbs": [x["name"] for x in h_tfbs],
            "phastConsElement": [x["name"] for x in h_phast],
            "ensembl_reg": [x.get("feature_type") for x in h_ens],
        })

# Also check the broader high_contrast_sites (in case any are outside the 83)
extra_hc = [x for x in high_contrast_sites if not x["in_D_specific_83"]]
extra_hc_hits = []
for s in extra_hc:
    p = s["pos"]
    h_ccre3 = overlaps(p, ccre3)
    h_ccre4 = overlaps(p, ccre4)
    h_dnase = overlaps(p, dnase)
    h_tfbs  = overlaps(p, tfbs)
    h_phast = overlaps(p, phast_el)
    if any([h_ccre3, h_ccre4, h_dnase, h_tfbs, h_phast]):
        extra_hc_hits.append({"pos": p, "ccre3": len(h_ccre3), "ccre4": len(h_ccre4), "dnase": len(h_dnase), "tfbs": [x["name"] for x in h_tfbs], "phastCons": len(h_phast)})

results["check2_markers_vs_elements"] = {
    "n_D_specific_markers": len(d_sites),
    "n_high_contrast_in_block": len(high_contrast_sites),
    "n_extra_high_contrast_outside_83": len(extra_hc),
    "extra_high_contrast_overlaps": extra_hc_hits,
    "counts_among_83_D_markers": {
        "in_encode3_cCRE": sum(1 for s in d_sites if overlaps(s["pos"], ccre3)),
        "in_encode4_cCRE": sum(1 for s in d_sites if overlaps(s["pos"], ccre4)),
        "in_dnase_cluster": sum(1 for s in d_sites if overlaps(s["pos"], dnase)),
        "in_tfbs_cluster": sum(1 for s in d_sites if overlaps(s["pos"], tfbs)),
        "in_phastConsElement100way": sum(1 for s in d_sites if overlaps(s["pos"], phast_el)),
        "in_ensembl_reg": sum(1 for s in d_sites if overlaps(s["pos"], ens_reg, is_0based=False)),
        "phyloP_ge_2": sum(1 for v in all_marker_phylop if v >= 2.0),
        "phastCons_ge_0p5": sum(1 for v in all_marker_phast if v >= 0.5),
    },
    "marker_phyloP_mean": round(float(np.mean(all_marker_phylop)), 4),
    "marker_phyloP_max": round(float(np.max(all_marker_phylop)), 4),
    "marker_phastCons_mean": round(float(np.mean(all_marker_phast)), 4),
    "marker_phastCons_max": round(float(np.max(all_marker_phast)), 4),
    "notable_marker_hits": marker_hits,
}
print("Check 2 summary:", json.dumps(results["check2_markers_vs_elements"]["counts_among_83_D_markers"]))

# ==============================================================================
# CHECK 3: The statin SNP rs7900909 (chr10:64,688,715 hg38; chr10:66,448,472 hg19)
# ==============================================================================
RS_POS38 = 64688715
idx_rs = np.where(z["pos"] == RS_POS38)[0]
rs_info = {"rsid": "rs7900909", "hg38_pos": RS_POS38, "hg19_pos": 66448472, "in_D_specific_83": RS_POS38 in d_pos_set}
if len(idx_rs) > 0:
    k = int(idx_rs[0])
    alleles_all_afr = H_hid[k, all_afr].astype(float)
    is_D_all_afr = (sc[all_afr] >= 0.75).astype(float)
    # r^2 in all Africans
    pA = alleles_all_afr.mean()
    pB = is_D_all_afr.mean()
    pAB = (alleles_all_afr * is_D_all_afr).mean()
    D_val = pAB - pA * pB
    r2 = (D_val ** 2) / (pA * (1 - pA) * pB * (1 - pB)) if (0 < pA < 1 and 0 < pB < 1) else 0.0
    D_max = min(pA * (1 - pB), (1 - pA) * pB) if D_val >= 0 else min(pA * pB, (1 - pA) * (1 - pB))
    D_prime = abs(D_val) / D_max if D_max > 0 else 0.0

    # Also check Altai Denisovan from stageZ4 den_full
    den_full = np.load("/workspace/ghost-dna/followup/stageZ4/den_full/chr10_D.npz")
    den_off = RS_POS38 - LO38
    den_gt_full = int(den_full["gt"][den_off]) if 0 <= den_off < len(den_full["gt"]) else -9

    rs_info.update({
        "found_in_chr10_D_npz": True,
        "ref": str(z["ref"][k]),
        "alt": str(z["alt"][k]),
        "afr_D_alt_count": int(H_hid[k, mem_afr].sum()),
        "afr_D_total": int(len(mem_afr)),
        "afr_D_alt_freq": round(float(H_hid[k, mem_afr].mean()), 4),
        "afr_nonD_alt_count": int(H_hid[k, nonm_afr].sum()),
        "afr_nonD_total": int(len(nonm_afr)),
        "afr_nonD_alt_freq": round(float(H_hid[k, nonm_afr].mean()), 4),
        "me_D_alt_count": int(H_hid[k, mem_me].sum()),
        "me_D_total": int(len(mem_me)),
        "me_D_alt_freq": round(float(H_hid[k, mem_me].mean()), 4) if len(mem_me) else None,
        "ooa_nonD_alt_count": int(H_hid[k, nonm_ooa].sum()),
        "ooa_nonD_total": int(len(nonm_ooa)),
        "ooa_nonD_alt_freq": round(float(H_hid[k, nonm_ooa].mean()), 4),
        "ld_with_D_in_AFR": {"r2": round(float(r2), 4), "D": round(float(D_val), 4), "D_prime": round(float(D_prime), 4)},
        "den_gt_in_npz": int(z["den"][k]),
        "den_gt_in_den_full": den_gt_full,
        "vin_gt_in_npz": int(z["vin"][k]),
        "phyloP100way": round(phylop_map.get(RS_POS38, float("nan")), 3),
        "phastCons100way": round(phast_map.get(RS_POS38, float("nan")), 3),
    })
else:
    rs_info["found_in_chr10_D_npz"] = False

# Pull GWAS Catalog v2 record for rs7900909
st_grs, data_grs = fetch_json("https://www.ebi.ac.uk/gwas/rest/api/v2/associations", params={"rs_id": "rs7900909"}, label="gwas_v2_rs7900909")
rs_info["gwas_v2_records"] = data_grs.get("_embedded", {}).get("associations", []) if isinstance(data_grs, dict) else []
rs_info["ucsc_gwasCatalog_in_block"] = track_data["gwasCatalog"]
results["check3_statin_snp_rs7900909"] = rs_info
print("Check 3 rs7900909:", json.dumps({k: v for k, v in rs_info.items() if k not in ("gwas_v2_records", "ucsc_gwasCatalog_in_block")}))

# ==============================================================================
# CHECK 4: Surrounding genes within ±2 Mb & 3D layout
# ==============================================================================
WIN2M_LO, WIN2M_HI = LO38 - 2_000_000, HI38 + 2_000_000
st_ref, data_ref = fetch_json(
    "https://api.genome.ucsc.edu/getData/track",
    params={"genome": "hg38", "track": "ncbiRefSeqCurated", "chrom": CHROM, "start": WIN2M_LO, "end": WIN2M_HI},
    label="ucsc_ncbiRefSeqCurated_2Mb"
)
st_kg2, data_kg2 = fetch_json(
    "https://api.genome.ucsc.edu/getData/track",
    params={"genome": "hg38", "track": "knownGene", "chrom": CHROM, "start": WIN2M_LO, "end": WIN2M_HI},
    label="ucsc_knownGene_2Mb"
)

def dist_to_block(s, e):
    if e < LO38: return -(LO38 - e)  # upstream (left)
    if s > HI38: return (s - HI38)   # downstream (right)
    return 0  # overlaps block

# Deduplicate RefSeq by gene symbol (name2)
refseq_genes = {}
for it in (data_ref.get("ncbiRefSeqCurated", []) if isinstance(data_ref, dict) else []):
    sym = it.get("name2") or it.get("name")
    s, e = it.get("txStart", it.get("chromStart")), it.get("txEnd", it.get("chromEnd"))
    is_coding = (it.get("cdsStart", 0) < it.get("cdsEnd", 0))
    if sym not in refseq_genes:
        refseq_genes[sym] = {"symbol": sym, "start": s, "end": e, "strand": it.get("strand"), "coding": is_coding}
    else:
        refseq_genes[sym]["start"] = min(refseq_genes[sym]["start"], s)
        refseq_genes[sym]["end"] = max(refseq_genes[sym]["end"], e)
        refseq_genes[sym]["coding"] = refseq_genes[sym]["coding"] or is_coding

for g in refseq_genes.values():
    g["signed_dist_bp"] = dist_to_block(g["start"], g["end"])
    g["abs_dist_kb"] = round(abs(g["signed_dist_bp"]) / 1000.0, 1)

refseq_list = sorted(refseq_genes.values(), key=lambda x: x["abs_dist_kb"])

# Also deduplicate GENCODE V50 (knownGene) by geneName for pseudogenes/lncRNAs like ANXA2P3, LINC02671
genc_genes = {}
for it in (data_kg2.get("knownGene", []) if isinstance(data_kg2, dict) else []):
    sym = it.get("geneName") or it.get("name")
    s, e = it.get("chromStart", it.get("txStart")), it.get("chromEnd", it.get("txEnd"))
    gt = it.get("geneType", "")
    if sym not in genc_genes:
        genc_genes[sym] = {"symbol": sym, "geneType": gt, "start": s, "end": e, "strand": it.get("strand")}
    else:
        genc_genes[sym]["start"] = min(genc_genes[sym]["start"], s)
        genc_genes[sym]["end"] = max(genc_genes[sym]["end"], e)
for g in genc_genes.values():
    g["signed_dist_bp"] = dist_to_block(g["start"], g["end"])
    g["abs_dist_kb"] = round(abs(g["signed_dist_bp"]) / 1000.0, 1)

genc_coding = sorted([g for g in genc_genes.values() if g["geneType"] == "protein_coding"], key=lambda x: x["abs_dist_kb"])
genc_nearest_all = sorted(genc_genes.values(), key=lambda x: x["abs_dist_kb"])[:20]

# Check named genes specifically
named_targets = ["ANXA2P3", "LINC02671", "REEP3", "JMJD1C", "CTNNA3", "NRBF2", "EGR2", "ADO", "ZNF365", "RTKN2", "ARID5B"]
named_verified = {}
for nm in named_targets:
    if nm in genc_genes:
        named_verified[nm] = genc_genes[nm]
    elif nm in refseq_genes:
        named_verified[nm] = refseq_genes[nm]
    else:
        named_verified[nm] = "not within ±2 Mb"

# Check GeneHancer interactions within ±200 kb for 3D / enhancer-gene clues
st_ghi, data_ghi = fetch_json(
    "https://api.genome.ucsc.edu/getData/track",
    params={"genome": "hg38", "track": "geneHancerInteractions", "chrom": CHROM, "start": LO38 - 200000, "end": HI38 + 200000},
    label="ucsc_geneHancerInteractions_200kb"
)
ghi_items = data_ghi.get("geneHancerInteractions", []) if isinstance(data_ghi, dict) else []
ghi_touching_block = [x for x in ghi_items if (x.get("sourceStart",0) <= HI38 and x.get("sourceEnd",0) >= LO38) or (x.get("targetStart",0) <= HI38 and x.get("targetEnd",0) >= LO38)]

# Check Ensembl / OpenTargets / 3D TADs: try UCSC known TAD subtrack names
tad_results = {}
for tad_tr in ["tadsEncodeGm12878", "tadsEncodeH1hesc", "tadsEncodeK562", "tadsEncodeImr90", "tadsEncodeA549", "tadsEncodeHepg2"]:
    st_t, dt = fetch_json(
        "https://api.genome.ucsc.edu/getData/track",
        params={"genome": "hg38", "track": tad_tr, "chrom": CHROM, "start": LO38, "end": HI38},
        label=f"ucsc_{tad_tr}"
    )
    if st_t == 200 and isinstance(dt, dict):
        tad_results[tad_tr] = dt.get(tad_tr, [])

results["check4_genes_2Mb_and_3D"] = {
    "refseq_curated_within_2Mb_count": len(refseq_list),
    "refseq_coding_within_2Mb": [g for g in refseq_list if g["coding"]],
    "gencode_V50_protein_coding_within_2Mb": genc_coding,
    "gencode_V50_20_nearest_all_types": genc_nearest_all,
    "named_genes_verified": named_verified,
    "geneHancerInteractions_within_200kb_count": len(ghi_items),
    "geneHancerInteractions_touching_block": ghi_touching_block,
    "ucsc_tads_checked": tad_results,
}
print(f"Check 4: {len(genc_coding)} protein-coding genes within ±2 Mb; nearest:", [(g["symbol"], g["abs_dist_kb"]) for g in genc_coding[:10]])

# ==============================================================================
# CHECK 5: eQTLs (GTEx v2 API) & GWAS Catalog v2 (±200 kb)
# ==============================================================================
# 5a. GTEx v2 singleTissueEqtl for all 83 D-markers + rs7900909 (batch by variantId in chunks of 25)
all_query_variants = []
for s in d_sites:
    all_query_variants.append(f"chr10_{s['pos']}_{s['ref']}_{s['alt']}_b38")
# Also include rs7900909 both alleles (T->C and T->A)
all_query_variants.append("chr10_64688715_T_C_b38")
all_query_variants.append("chr10_64688715_T_A_b38")
all_query_variants = sorted(set(all_query_variants))

gtex_hits_v8 = []
gtex_hits_v10 = []
gtex_errors = []
for ds_id, bucket in [("gtex_v8", gtex_hits_v8), ("gtex_v10", gtex_hits_v10)]:
    for i in range(0, len(all_query_variants), 20):
        chunk = all_query_variants[i:i+20]
        st_g, dg = fetch_json(
            "https://gtexportal.org/api/v2/association/singleTissueEqtl",
            params=[("datasetId", ds_id), ("itemsPerPage", "250")] + [("variantId", v) for v in chunk],
            label=f"gtex_{ds_id}_chunk{i}"
        )
        if st_g == 200 and isinstance(dg, dict):
            bucket.extend(dg.get("data", []))
        else:
            gtex_errors.append((ds_id, i, st_g, str(dg)[:120]))

# Also check if ANY of the 83 D-markers are even present in GTEx v8 reference panel (freq check)
gtex_ref_found = []
for i in range(0, len(all_query_variants), 20):
    chunk = all_query_variants[i:i+20]
    st_gr, dgr = fetch_json(
        "https://gtexportal.org/api/v2/reference/variant",
        params=[("datasetId", "gtex_v8"), ("itemsPerPage", "250")] + [("variantId", v) for v in chunk],
        label=f"gtex_v8_ref_chunk{i}"
    )
    if st_gr == 200 and isinstance(dgr, dict):
        gtex_ref_found.extend(dgr.get("data", []))

# 5b. GWAS Catalog v2 associations within ±200 kb (chr10:64,464,651-64,898,911)
st_gw, data_gw = fetch_json(
    "https://www.ebi.ac.uk/gwas/rest/api/v2/associations",
    params={"chromosome": "10", "bp_location_start": LO38 - 200000, "bp_location_end": HI38 + 200000, "size": 100},
    label="gwas_v2_200kb"
)
gwas_200kb = []
if isinstance(data_gw, dict):
    for a in data_gw.get("_embedded", {}).get("associations", []):
        gwas_200kb.append({
            "association_id": a.get("association_id"),
            "rs_ids": [x.get("rs_id") for x in a.get("snp_allele", [])] if a.get("snp_allele") else a.get("loci"),
            "pvalue": f"{a.get('pvalue_mantissa')}e{a.get('pvalue_exponent')}",
            "risk_frequency": a.get("risk_frequency"),
            "efo_traits": [t.get("efo_trait") for t in a.get("efo_traits", [])],
            "reported_trait": a.get("reported_trait"),
            "study_accession": a.get("accession_id"),
            "pubmed_id": a.get("pubmed_id"),
            "locations": a.get("locations"),
            "snp_allele": a.get("snp_allele"),
        })

# Also UCSC gwasCatalog within ±200 kb
st_ugw, data_ugw = fetch_json(
    "https://api.genome.ucsc.edu/getData/track",
    params={"genome": "hg38", "track": "gwasCatalog", "chrom": CHROM, "start": LO38 - 200000, "end": HI38 + 200000},
    label="ucsc_gwasCatalog_200kb"
)
ucsc_gwas_200kb = []
for x in (data_ugw.get("gwasCatalog", []) if isinstance(data_ugw, dict) else []):
    ucsc_gwas_200kb.append({
        "rsid": x.get("name"),
        "pos": x.get("chromEnd"),
        "dist_to_block_bp": dist_to_block(x.get("chromStart",0), x.get("chromEnd",0)),
        "trait": x.get("trait"),
        "pValue": x.get("pValue"),
        "riskAllele": x.get("riskAllele"),
        "pubMedID": x.get("pubMedID"),
        "initSample": x.get("initSample"),
    })

results["check5_eqtl_and_gwas"] = {
    "gtex_variants_queried": len(all_query_variants),
    "gtex_v8_variants_present_in_gtex_panel": len(gtex_ref_found),
    "gtex_v8_sample_present_variants": [{"variantId": x.get("variantId"), "snpId": x.get("snpId"), "maf01": x.get("maf01")} for x in gtex_ref_found[:10]],
    "gtex_v8_eqtl_hits_count": len(gtex_hits_v8),
    "gtex_v8_eqtl_hits": gtex_hits_v8[:20],
    "gtex_v10_eqtl_hits_count": len(gtex_hits_v10),
    "gtex_v10_eqtl_hits": gtex_hits_v10[:20],
    "gtex_errors": gtex_errors[:5],
    "gwas_v2_200kb_count": len(gwas_200kb),
    "gwas_v2_200kb": gwas_200kb,
    "ucsc_gwasCatalog_200kb_count": len(ucsc_gwas_200kb),
    "ucsc_gwasCatalog_200kb": ucsc_gwas_200kb,
}
results["total_bytes_downloaded"] = TOTAL_BYTES

with open(OUT_JSON, "w") as f:
    json.dump(results, f, indent=2)

print(f"\nDONE! Total bytes logged: {TOTAL_BYTES:,} ({TOTAL_BYTES/1e6:.2f} MB)")
print(f"GTEx v8 present in panel: {len(gtex_ref_found)}/{len(all_query_variants)}; v8 eQTL hits: {len(gtex_hits_v8)}; v10 eQTL hits: {len(gtex_hits_v10)}")
print(f"UCSC GWAS Catalog ±200kb: {len(ucsc_gwas_200kb)} hits; GWAS v2 API ±200kb: {len(gwas_200kb)} hits")
