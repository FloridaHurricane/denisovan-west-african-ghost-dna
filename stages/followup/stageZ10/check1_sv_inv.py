#!/usr/bin/env python3
"""Stage Z10 Check 1: Flipped or copied DNA (Inversion / SV / SegDup / 30x edge reads).
UNTESTED HYPOTHESIS WORK. Open data only, free local Python (<=2 threads).
"""
import os, sys, json, glob, time, shutil, subprocess, urllib.request
import numpy as np
import pandas as pd

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["REF_PATH"] = "/nonexistent"
os.environ["REF_CACHE"] = "/nonexistent"

Z10 = "/workspace/ghost-dna/stageZ10/"
SC = Z10 + "scratch/"
RES = Z10 + "results/"
os.makedirs(SC, exist_ok=True)
os.makedirs(RES, exist_ok=True)

# Coordinates
HG19_S, HG19_E = 66424408, 66458668
HG38_S, HG38_E = 64664651, 64698911
bytes_downloaded = 0

def fetch_json(url):
    global bytes_downloaded
    req = urllib.request.Request(url, headers={"User-Agent": "GhostDNA-Z10/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        raw = r.read()
        bytes_downloaded += len(raw)
        return json.loads(raw.decode("utf-8"))

def ucsc_track(genome, track, chrom, start, end):
    url = f"https://api.genome.ucsc.edu/getData/track?genome={genome};track={track};chrom={chrom};start={start};end={end}"
    try:
        j = fetch_json(url)
        rows = j.get(track, [])
        return {"ok": True, "count": len(rows), "rows": rows}
    except Exception as e:
        return {"ok": False, "error": str(e), "count": 0, "rows": []}

print("=== 1A. UCSC Tracks (SegDups, gnomAD-SV, dbVar, DGV) ===")
tracks_summary = {}

# SegDups within +-1 Mb
for genome, s, e in [("hg19", HG19_S, HG19_E), ("hg38", HG38_S, HG38_E)]:
    sd = ucsc_track(genome, "genomicSuperDups", "chr10", s - 1_000_000, e + 1_000_000)
    in_tract = [r for r in sd["rows"] if r["chromEnd"] > s and r["chromStart"] < e]
    dists = []
    for r in sd["rows"]:
        if r["chromEnd"] <= s:
            dists.append(s - r["chromEnd"])
        elif r["chromStart"] >= e:
            dists.append(r["chromStart"] - e)
        else:
            dists.append(0)
    tracks_summary[f"{genome}_genomicSuperDups"] = {
        "in_tract_count": len(in_tract),
        "within_1Mb_count": len(sd["rows"]),
        "nearest_bp": min(dists) if dists else ">1000000",
    }
    print(f"  {genome} genomicSuperDups: in_tract={len(in_tract)}, within_1Mb={len(sd['rows'])}, nearest_bp={tracks_summary[f'{genome}_genomicSuperDups']['nearest_bp']}")

# gnomAD-SV (hg19), dbVar (hg38 & hg19), DGV (hg38 & hg19) in tract +-100 kb
sv_queries = [
    ("hg19", "gnomadSvFull", HG19_S - 100_000, HG19_E + 100_000, HG19_S, HG19_E),
    ("hg38", "dbVar_common_global", HG38_S - 100_000, HG38_E + 100_000, HG38_S, HG38_E),
    ("hg38", "dbVar_common_african", HG38_S - 100_000, HG38_E + 100_000, HG38_S, HG38_E),
    ("hg38", "dbVar_common_byrska_bishop", HG38_S - 100_000, HG38_E + 100_000, HG38_S, HG38_E),
    ("hg19", "dbVar_common_gnomad", HG19_S - 100_000, HG19_E + 100_000, HG19_S, HG19_E),
    ("hg19", "dbVar_common_1000g", HG19_S - 100_000, HG19_E + 100_000, HG19_S, HG19_E),
    ("hg38", "dgvMerged", HG38_S - 100_000, HG38_E + 100_000, HG38_S, HG38_E),
]

for genome, trk, qs, qe, ts, te in sv_queries:
    res = ucsc_track(genome, trk, "chr10", qs, qe)
    rows = res["rows"]
    in_tract = [r for r in rows if r.get("chromEnd", 0) > ts and r.get("chromStart", 0) < te]
    invs_all = []
    invs_tract = []
    for r in rows:
        svt = str(r.get("svtype") or r.get("svType") or r.get("varType") or r.get("variantType") or r.get("subType") or "").lower()
        nm = str(r.get("name") or "").lower()
        if "inv" in svt or nm.startswith("inv_"):
            invs_all.append({
                "name": r.get("name"),
                "start": r.get("chromStart"),
                "end": r.get("chromEnd"),
                "type": r.get("svType") or r.get("varType") or r.get("variantType") or r.get("subType"),
                "af": r.get("af") or r.get("AF") or r.get("afr_af") or r.get("freq"),
                "overlaps_tract": bool(r.get("chromEnd", 0) > ts and r.get("chromStart", 0) < te),
            })
            if r.get("chromEnd", 0) > ts and r.get("chromStart", 0) < te:
                invs_tract.append(invs_all[-1])
    # Also check any SV in tract whose span covers >=50% of tract (17 kb)
    big_in_tract = []
    for r in in_tract:
        ov = min(r.get("chromEnd", 0), te) - max(r.get("chromStart", 0), ts)
        if ov >= 10000:
            big_in_tract.append({
                "name": r.get("name"),
                "start": r.get("chromStart"),
                "end": r.get("chromEnd"),
                "overlap_bp": ov,
                "type": r.get("svType") or r.get("varType") or r.get("variantType") or r.get("subType") or r.get("svtype"),
                "af": r.get("af") or r.get("AF") or r.get("freq") or r.get("observedGains"),
            })
    tracks_summary[f"{genome}_{trk}"] = {
        "ok": res["ok"],
        "within_100kb": len(rows),
        "in_tract": len(in_tract),
        "inversions_within_100kb": invs_all,
        "inversions_in_tract": invs_tract,
        "large_svs_in_tract_ge10kb": big_in_tract[:10],
    }
    print(f"  {genome} {trk}: ±100kb={len(rows)}, in_tract={len(in_tract)}, INVs_100kb={len(invs_all)}, INVs_tract={len(invs_tract)}, big>=10kb={len(big_in_tract)}")

# Bismap 100-mer mappability on hg38
bm = ucsc_track("hg38", "bismap100Quantitative", "chr10", HG38_S, HG38_E)
if bm["ok"] and bm["rows"]:
    vals = [r["value"] for r in bm["rows"] if "value" in r]
    tracks_summary["hg38_bismap100"] = {"n_pts": len(vals), "mean": float(np.mean(vals)) if vals else None, "min": float(np.min(vals)) if vals else None}
    print(f"  hg38 bismap100: mean={tracks_summary['hg38_bismap100']['mean']:.5f}")

print("\n=== 1B. Stage X per-sample 1-kb edge bin check (8 homD vs 9 noD) ===")
x_depth = json.load(open("/workspace/ghost-dna/followup/stageX/results/stageX_30x_depth.json"))
homD_samples = [k for k, v in x_depth["samples"].items() if v == "homD"]
noD_samples = [k for k, v in x_depth["samples"].items() if v == "noD"]
R0 = 64564651
# Left edge bin: 64,664,651 -> bin 100 (99..101); Right edge bin: 64,698,911 -> bin 134 (133..135)
left_bins = [98, 99, 100, 101]
right_bins = [132, 133, 134, 135]

edge_npz_stats = {"homD": {}, "noD": {}}
for grp, slist in [("homD", homD_samples), ("noD", noD_samples)]:
    vals = {k: [] for k in ["left_disc", "right_disc", "left_far", "right_far", "left_clip", "right_clip", "left_sa", "right_sa", "left_dep", "right_dep"]}
    for s in slist:
        fn = f"/workspace/ghost-dna/followup/stageX/results/per_sample/{s}.npz"
        if not os.path.exists(fn): continue
        d = np.load(fn)
        for side, bins in [("left", left_bins), ("right", right_bins)]:
            n_r = float(d["M_n"][bins].sum())
            n_p = float(d["M_paired"][bins].sum())
            vals[f"{side}_disc"].append(float(d["M_disc"][bins].sum()) / max(n_p, 1))
            vals[f"{side}_far"].append(float(d["M_mate_far"][bins].sum()) / max(n_p, 1))
            vals[f"{side}_clip"].append(float(d["M_clip"][bins].sum()) / max(n_r, 1))
            vals[f"{side}_sa"].append(float(d["M_sa"][bins].sum()) / max(n_r, 1))
            vals[f"{side}_dep"].append(float(d["D_all"][bins].mean()))
    edge_npz_stats[grp] = {k: {"mean": round(float(np.mean(v)), 5), "sd": round(float(np.std(v)), 5)} for k, v in vals.items()}
print("  Edge 4-kb bin means (homD vs noD):")
for k in ["left_disc", "right_disc", "left_far", "right_far", "left_clip", "right_clip", "left_sa", "right_sa"]:
    print(f"    {k:12s}: homD={edge_npz_stats['homD'][k]['mean']:.5f} vs noD={edge_npz_stats['noD'][k]['mean']:.5f}")

print("\n=== 1C. Direct 30x CRAM inversion-signature check (FF/RR same-strand pairs & breakpoint SA/clips) ===")
# Pick 2 homD + 2 noD from Stage W/X plan
plan = pd.read_csv("/workspace/ghost-dna/followup/stageX/results/stageW_30x_sample_plan.tsv", sep="\t")
chosen = ["NA18504", "NA19324", "NA18923", "NA19385"]
sub = plan[plan["sample"].isin(chosen)].copy()

# Build minimal hg38 chr10 reference window (64,650,000 - 64,715,000)
CHRLEN = 133797422
WIN0, WIN1 = 64550000, 64800000
reffa = SC + "chr10_z10.fa"
if not os.path.exists(reffa + ".fai"):
    j = fetch_json(f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr10;start={WIN0};end={WIN1}")
    dna = j["dna"].upper().encode()
    seq = bytearray(b"N" * CHRLEN)
    seq[WIN0:WIN1] = dna
    with open(reffa, "wb") as o:
        o.write(b">chr10\n")
        for i in range(0, CHRLEN, 60):
            o.write(seq[i:i+60]); o.write(b"\n")
    with open(reffa + ".fai", "w") as o:
        o.write(f"chr10\t{CHRLEN}\t7\t60\t61\n")

import pysam

def http_range(url, a=None, b=None):
    global bytes_downloaded
    cmd = ["curl", "-sL", "-m", "60", "--retry", "2"]
    if a is not None and b is not None:
        cmd += ["-r", f"{a}-{b}"]
    cmd.append(url)
    p = subprocess.run(cmd, capture_output=True, check=True)
    bytes_downloaded += len(p.stdout)
    return p.stdout

cram_inv_results = {}
CHR10_ID = 9
Q0, Q1 = 64660000, 64704000  # 44 kb covering tract +-4.5 kb

for _, row in sub.iterrows():
    s = row["sample"]
    grp = row["group"]
    url = row["path"].replace("ftp://", "https://")
    cf = SC + f"{s}.cram"
    cr = cf + ".crai"
    crai_bytes = http_range(url + ".crai")
    assert crai_bytes[:2] == b"\x1f\x8b", f"bad crai for {s}"
    open(cr, "wb").write(crai_bytes)
    c = pd.read_csv(cr, sep="\t", header=None, compression="gzip", names=["seq", "start", "span", "cont", "slice_off", "slice_size"])
    allc = np.array(sorted(c.cont.unique()))
    c10 = c[c.seq == CHR10_ID]
    sel = c10[(c10.start <= Q1) & (c10.start + c10.span >= Q0)].sort_values("cont")
    conts = sorted(set(sel.cont))
    ranges = []
    for co in conts:
        idx = np.searchsorted(allc, co, "right")
        nxt = int(allc[idx]) if idx < len(allc) else int(co) + 100000
        ranges.append((int(co), nxt - 1))
    last_next = ranges[-1][1] + 1
    i = np.searchsorted(allc, last_next)
    ranges.append((int(last_next), int(allc[i+1]) - 1 if i + 1 < len(allc) else int(last_next) + 100000))
    # Get file size
    hd = subprocess.run(["curl", "-sIL", "-m", "30", url], capture_output=True, text=True).stdout.lower()
    cl = [l.split(":")[1].strip() for l in hd.splitlines() if l.startswith("content-length")]
    size = int(cl[-1])
    hdr_end = int(allc.min())
    with open(cf, "wb") as fd:
        fd.truncate(size)
        fd.seek(size - 38); fd.write(http_range(url, size - 38, size - 1))
        fd.seek(0); fd.write(http_range(url, 0, hdr_end - 1))
        for a, e in ranges:
            e = min(e, size - 39)
            if e >= a:
                fd.seek(a); fd.write(http_range(url, a, e))

    bam = pysam.AlignmentFile(cf, "rc", reference_filename=reffa, index_filename=cr)
    st = {
        "group": grp, "total_paired": 0,
        "ff_rr_all": 0, "ff_rr_left_edge": 0, "ff_rr_right_edge": 0,
        "span_15to50kb": 0, "span_15to50kb_ff_rr": 0,
        "sa_left_edge": 0, "sa_right_edge": 0, "sa_spanning_edges": 0,
        "clip_ge15bp_left_1kb": 0, "clip_ge15bp_right_1kb": 0,
    }
    for r in bam.fetch("chr10", Q0, Q1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        p = r.reference_start
        in_left = (HG38_S - 3000 <= p <= HG38_S + 3000)
        in_right = (HG38_E - 3000 <= p <= HG38_E + 3000)
        # Soft-clips >= 15 bp within +-1 kb of edges
        cig = r.cigartuples or []
        sc_max = max([l for op, l in cig if op == 4], default=0)
        if sc_max >= 15:
            if abs(p - HG38_S) <= 1000: st["clip_ge15bp_left_1kb"] += 1
            if abs(p - HG38_E) <= 1000: st["clip_ge15bp_right_1kb"] += 1
        # Split reads (SA)
        if r.has_tag("SA"):
            if in_left: st["sa_left_edge"] += 1
            if in_right: st["sa_right_edge"] += 1
            sa_str = r.get_tag("SA")
            for part in sa_str.split(";"):
                if not part: continue
                cols = part.split(",")
                if cols[0] == "chr10":
                    sa_pos = int(cols[1])
                    if (in_left and abs(sa_pos - HG38_E) <= 5000) or (in_right and abs(sa_pos - HG38_S) <= 5000):
                        st["sa_spanning_edges"] += 1
        if r.is_paired and not r.mate_is_unmapped and r.next_reference_id == r.reference_id:
            st["total_paired"] += 1
            same_strand = (r.is_reverse == r.mate_is_reverse)
            tlen = abs(r.template_length)
            if same_strand:
                st["ff_rr_all"] += 1
                if in_left: st["ff_rr_left_edge"] += 1
                if in_right: st["ff_rr_right_edge"] += 1
            if 15000 <= tlen <= 50000:
                st["span_15to50kb"] += 1
                if same_strand:
                    st["span_15to50kb_ff_rr"] += 1
    bam.close()
    os.remove(cf); os.remove(cr)
    cram_inv_results[s] = st
    print(f"  {s} ({grp}): paired={st['total_paired']}, FF/RR_all={st['ff_rr_all']} (L={st['ff_rr_left_edge']}, R={st['ff_rr_right_edge']}), span15-50kb={st['span_15to50kb']} (FF/RR={st['span_15to50kb_ff_rr']}), SA_spanning={st['sa_spanning_edges']}, clip15_L={st['clip_ge15bp_left_1kb']}, clip15_R={st['clip_ge15bp_right_1kb']}")

# Clean up reference scratch
if os.path.exists(reffa): os.remove(reffa)
if os.path.exists(reffa + ".fai"): os.remove(reffa + ".fai")

out = {
    "target_hg19": f"chr10:{HG19_S}-{HG19_E}",
    "target_hg38": f"chr10:{HG38_S}-{HG38_E}",
    "bytes_downloaded": bytes_downloaded,
    "ucsc_tracks": tracks_summary,
    "stageX_edge_4kb_bins": edge_npz_stats,
    "cram_inversion_check": cram_inv_results,
    "prior_stages_cited": {
        "stageT_mappability": {"mean_CRG100": 0.99974, "frac_unique": 0.99953, "repeat_bp": 20139, "repeat_pct": 58.78},
        "stageV_1000G_phase3_SV": {"n_inv_within_100kb": 0, "max_AFR_hap_r2": 0.0007},
        "stageX_30x_SV_and_depth": {
            "n_inv_within_100kb": 0, "max_AFR_geno_r2": 0.0357,
            "tract_flank_depth_ratio_homD": 0.996, "tract_flank_depth_ratio_noD": 1.000, "depth_p": 0.48,
            "mean_MAPQ_homD": 59.94, "mean_MAPQ_noD": 59.94,
            "discordant_homD_pct": 0.67, "discordant_noD_pct": 0.65, "discordant_p": 0.54,
            "split_SA_homD_pct": 0.07, "split_SA_noD_pct": 0.08, "split_SA_p": 0.96,
            "allele_balance_83_sites_homD": 0.9999,
        },
    },
}
with open(RES + "check1_sv_inv.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved check1_sv_inv.json (total bytes downloaded: {bytes_downloaded/1e6:.2f} MB)")
