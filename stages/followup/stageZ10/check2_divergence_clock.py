#!/usr/bin/env python3
"""Stage Z10 Check 2: Fast-changing DNA (Human-Chimp & Human-Gorilla divergence,
ancestral allele polarization at 83 D-tagging sites, local-divergence-scaled ages).
UNTESTED HYPOTHESIS WORK. Open data only (Ensembl EPO primates REST API, GRCh38).
"""
import os, json, time, urllib.request, urllib.error
import numpy as np

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"

Z10 = "/workspace/ghost-dna/stageZ10/"
RES = Z10 + "results/"
os.makedirs(RES, exist_ok=True)

HG38_S, HG38_E = 64664651, 64698911
WIN = HG38_E - HG38_S  # 34,260 bp
bytes_downloaded = 0

def fetch_epo(chrom, start, end, retries=3):
    """Fetch Ensembl EPO primate alignment for GRCh38 region (1-based inclusive)."""
    global bytes_downloaded
    url = f"https://rest.ensembl.org/alignment/region/human/{chrom}:{start}-{end}?species_set_group=primates;method=EPO;content-type=application/json"
    for att in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "GhostDNA-Z10/1.0", "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=45) as r:
                raw = r.read()
                bytes_downloaded += len(raw)
                return json.loads(raw.decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(2 * (att + 1))
                continue
            if att == retries - 1:
                raise
            time.sleep(1.5)
        except Exception:
            if att == retries - 1:
                raise
            time.sleep(1.5)
    return []

def parse_epo_divergence(blocks, want_positions=None):
    """Compute human-chimp and human-gorilla substitution divergence (excluding indels/N).
    Optionally extract exact chimp/gorilla bases at 1-based GRCh38 positions in want_positions (set).
    """
    hc_aligned = 0; hc_diff = 0
    hg_aligned = 0; hg_diff = 0
    cg_aligned = 0; cg_diff = 0
    pos_calls = {} if want_positions is not None else None
    valid = {"A", "C", "G", "T"}

    for blk in blocks:
        alns = blk.get("alignments", [])
        hum = [a for a in alns if a.get("species") == "homo_sapiens"]
        if not hum:
            continue
        h = hum[0]
        hseq = h["seq"].upper()
        hstart = int(h["start"])
        hstrand = int(h.get("strand", 1))
        chimps = [a for a in alns if a.get("species") == "pan_troglodytes"]
        gors = [a for a in alns if a.get("species") == "gorilla_gorilla"]
        cseq = chimps[0]["seq"].upper() if chimps else None
        gseq = gors[0]["seq"].upper() if gors else None

        pos = hstart if hstrand == 1 else int(h["end"])
        step = 1 if hstrand == 1 else -1

        for i, hb in enumerate(hseq):
            if hb != "-":
                cur_pos = pos
                pos += step
            else:
                cur_pos = None

            if hb in valid:
                cb = cseq[i] if cseq is not None and i < len(cseq) else None
                gb = gseq[i] if gseq is not None and i < len(gseq) else None
                if cb in valid:
                    hc_aligned += 1
                    if hb != cb:
                        hc_diff += 1
                if gb in valid:
                    hg_aligned += 1
                    if hb != gb:
                        hg_diff += 1
                if cb in valid and gb in valid:
                    cg_aligned += 1
                    if cb != gb:
                        cg_diff += 1
                if pos_calls is not None and cur_pos in want_positions:
                    pos_calls[cur_pos] = {
                        "human_epo": hb,
                        "chimp": cb if cb in valid else ("-" if cb == "-" else None),
                        "gorilla": gb if gb in valid else ("-" if gb == "-" else None),
                    }

    return {
        "hc_aligned": hc_aligned, "hc_diff": hc_diff,
        "d_hc": round(hc_diff / hc_aligned, 6) if hc_aligned else None,
        "hg_aligned": hg_aligned, "hg_diff": hg_diff,
        "d_hg": round(hg_diff / hg_aligned, 6) if hg_aligned else None,
        "cg_aligned": cg_aligned, "cg_diff": cg_diff,
        "d_cg": round(cg_diff / cg_aligned, 6) if cg_aligned else None,
        "pos_calls": pos_calls,
    }

def query_window(chrom, start, end, chunk=18000, want_positions=None):
    """Query a window in chunks <= chunk bp and aggregate divergence."""
    tot = {"hc_aligned": 0, "hc_diff": 0, "hg_aligned": 0, "hg_diff": 0, "cg_aligned": 0, "cg_diff": 0}
    calls = {} if want_positions is not None else None
    cur = start
    while cur <= end:
        ce = min(end, cur + chunk - 1)
        blks = fetch_epo(chrom, cur, ce)
        r = parse_epo_divergence(blks, want_positions=want_positions)
        for k in tot:
            tot[k] += r[k]
        if calls is not None and r["pos_calls"]:
            calls.update(r["pos_calls"])
        cur = ce + 1
        time.sleep(0.12)
    tot["d_hc"] = round(tot["hc_diff"] / tot["hc_aligned"], 6) if tot["hc_aligned"] else None
    tot["d_hg"] = round(tot["hg_diff"] / tot["hg_aligned"], 6) if tot["hg_aligned"] else None
    tot["d_cg"] = round(tot["cg_diff"] / tot["cg_aligned"], 6) if tot["cg_aligned"] else None
    if calls is not None:
        tot["pos_calls"] = calls
    return tot

print("=== 2A. Block D & sub-windows (EPO primates, GRCh38) ===")
d_sites = json.load(open("/workspace/ghost-dna/followup/stageX/results/D_specific_sites_hg38.json"))
want_pos = {int(s["pos"]) for s in d_sites}

d_full = query_window("10", HG38_S, HG38_E, chunk=18000, want_positions=want_pos)
d_0_5 = query_window("10", HG38_S, HG38_S + 5000 - 1, chunk=18000)
d_5_15 = query_window("10", HG38_S + 5000, HG38_S + 15000 - 1, chunk=18000)
d_15_34 = query_window("10", HG38_S + 15000, HG38_E, chunk=20000)

print(f"  Block D full (34.3 kb): d_HC={d_full['d_hc']*100:.3f}% ({d_full['hc_diff']}/{d_full['hc_aligned']}), d_HG={d_full['d_hg']*100:.3f}% ({d_full['hg_diff']}/{d_full['hg_aligned']})")
print(f"  Block D 0-5 kb:         d_HC={d_0_5['d_hc']*100:.3f}%, d_HG={d_0_5['d_hg']*100:.3f}%")
print(f"  Block D 5-15 kb patch:  d_HC={d_5_15['d_hc']*100:.3f}%, d_HG={d_5_15['d_hg']*100:.3f}%")
print(f"  Block D 15-34.3kb core: d_HC={d_15_34['d_hc']*100:.3f}%, d_HG={d_15_34['d_hg']*100:.3f}%")

print("\n=== 2B. Ancestral allele polarization at all 83 D-tagging marker sites ===")
pos_calls = d_full.pop("pos_calls")
anc_counts = {
    "total": len(d_sites),
    "chimp_called": 0, "gorilla_called": 0, "both_called_agree": 0,
    "D_is_ancestral_chimp": 0, "Ord_is_ancestral_chimp": 0, "other_chimp": 0,
    "D_is_ancestral_gorilla": 0, "Ord_is_ancestral_gorilla": 0, "other_gorilla": 0,
    "D_is_ancestral_consensus": 0, "Ord_is_ancestral_consensus": 0, "ambiguous_or_missing": 0,
}
site_details = []
for s in d_sites:
    p = int(s["pos"])
    da = s["Dallele"]
    oa = s["other"]
    c = pos_calls.get(p, {})
    cb = c.get("chimp")
    gb = c.get("gorilla")
    if cb in ("A", "C", "G", "T"):
        anc_counts["chimp_called"] += 1
        if cb == da: anc_counts["D_is_ancestral_chimp"] += 1
        elif cb == oa: anc_counts["Ord_is_ancestral_chimp"] += 1
        else: anc_counts["other_chimp"] += 1
    if gb in ("A", "C", "G", "T"):
        anc_counts["gorilla_called"] += 1
        if gb == da: anc_counts["D_is_ancestral_gorilla"] += 1
        elif gb == oa: anc_counts["Ord_is_ancestral_gorilla"] += 1
        else: anc_counts["other_gorilla"] += 1
    if cb in ("A", "C", "G", "T") and gb in ("A", "C", "G", "T") and cb == gb:
        anc_counts["both_called_agree"] += 1
        if cb == da: anc_counts["D_is_ancestral_consensus"] += 1
        elif cb == oa: anc_counts["Ord_is_ancestral_consensus"] += 1
        else: anc_counts["ambiguous_or_missing"] += 1
    else:
        anc_counts["ambiguous_or_missing"] += 1
    site_details.append({"pos_hg38": p, "D": da, "Ord": oa, "chimp": cb, "gorilla": gb})

print(f"  83 D-tagging sites: chimp called={anc_counts['chimp_called']}, gorilla called={anc_counts['gorilla_called']}, both agree={anc_counts['both_called_agree']}")
print(f"  By chimp:     D ancestral={anc_counts['D_is_ancestral_chimp']}, Ordinary ancestral={anc_counts['Ord_is_ancestral_chimp']}, other={anc_counts['other_chimp']}")
print(f"  By gorilla:   D ancestral={anc_counts['D_is_ancestral_gorilla']}, Ordinary ancestral={anc_counts['Ord_is_ancestral_gorilla']}, other={anc_counts['other_gorilla']}")
print(f"  Consensus:    D ancestral={anc_counts['D_is_ancestral_consensus']}, Ordinary ancestral={anc_counts['Ord_is_ancestral_consensus']}, ambig/miss={anc_counts['ambiguous_or_missing']}")

print("\n=== 2C. Flanking windows (10 left + 10 right, 34.3 kb each) ===")
flanks = []
for k in list(range(-10, 0)) + list(range(1, 11)):
    ws = HG38_S + k * WIN
    we = ws + WIN - 1
    r = query_window("10", ws, we, chunk=35000)
    r["offset_idx"] = k
    r["start"] = ws
    r["end"] = we
    flanks.append(r)
flank_hc = [f["d_hc"] for f in flanks if f["d_hc"] is not None]
flank_hg = [f["d_hg"] for f in flanks if f["d_hg"] is not None]
print(f"  Flanks (n={len(flank_hc)}): d_HC mean={np.mean(flank_hc)*100:.3f}%, median={np.median(flank_hc)*100:.3f}%, range=[{np.min(flank_hc)*100:.3f}%, {np.max(flank_hc)*100:.3f}%]")
print(f"  Flanks (n={len(flank_hg)}): d_HG mean={np.mean(flank_hg)*100:.3f}%, median={np.median(flank_hg)*100:.3f}%")

print("\n=== 2D. 30 random 34.3-kb windows across chr10 ===")
rng = np.random.default_rng(20261217)
# Avoid telomeres (0-3Mb, 131-133.8Mb) and centromere (37-43Mb)
candidates = []
while len(candidates) < 30:
    p = int(rng.integers(3_000_000, 130_000_000))
    if 37_000_000 <= p <= 43_000_000:
        continue
    if abs(p - HG38_S) < 500_000:
        continue
    candidates.append(p)
candidates.sort()

rand_wins = []
for p in candidates:
    r = query_window("10", p, p + WIN - 1, chunk=35000)
    if r["hc_aligned"] >= 10000:
        r["start"] = p
        r["end"] = p + WIN - 1
        rand_wins.append(r)

rand_hc = np.array([w["d_hc"] for w in rand_wins])
rand_hg = np.array([w["d_hg"] for w in rand_wins if w["d_hg"] is not None])
pct_hc_chr10 = float(np.mean(rand_hc <= d_full["d_hc"]) * 100.0)
pct_hg_chr10 = float(np.mean(rand_hg <= d_full["d_hg"]) * 100.0)
print(f"  Chr10 random windows (n={len(rand_wins)}): d_HC mean={rand_hc.mean()*100:.3f}%, median={np.median(rand_hc)*100:.3f}%, IQR=[{np.percentile(rand_hc,25)*100:.3f}%, {np.percentile(rand_hc,75)*100:.3f}%]")
print(f"  Chr10 random windows: d_HG mean={rand_hg.mean()*100:.3f}%, median={np.median(rand_hg)*100:.3f}%")
print(f"  Block D percentile on chr10: d_HC={pct_hc_chr10:.1f}th pct, d_HG={pct_hg_chr10:.1f}th pct")

print("\n=== 2E. Local-divergence-scaled age estimates ===")
# Load Stage Z6 pairwise per-10kb distances (callable sites)
popB = json.load(open("/workspace/ghost-dna/followup/stageZ6/results/chr10_popB.json"))
genome_avg_hc = 0.0123  # Chimpanzee Sequencing and Analysis Consortium 2005 (1.23% genome-wide)

def rescale_block(label, per10kb, local_d_hc, local_d_hg):
    # Uncalibrated uses mu = 0.5e-9 /bp/yr -> T = d / (2*mu) = per10kb * 100 ka
    # Local HC calibrated: T = (d / local_d_hc) * T_hc (6.0 Ma and 6.5 Ma)
    # Local HG calibrated: T = (d / local_d_hg) * T_hg (8.5 Ma)
    # Note: for ancient samples (Den ~70 ka, Vin ~50 ka), add half their age (35 ka / 25 ka) as in Stage Z4/Z6
    out = {"local_d_hc": local_d_hc, "local_d_hg": local_d_hg, "ratio_vs_genome_1p23pct": round(local_d_hc / genome_avg_hc, 4), "pairs": {}}
    arch_shift = {"D_Den": 35.0, "OrdA_Den": 35.0, "OrdA_Vin": 25.0, "D_Vin": 25.0}
    for pair in ["OrdA_D", "OrdA_Den", "D_Den", "D_D", "OrdA_OrdA", "OrdA_Vin"]:
        d = per10kb[pair] / 10000.0
        sh = arch_shift.get(pair, 0.0)
        out["pairs"][pair] = {
            "d_per10kb": per10kb[pair],
            "uncal_ka_mu0p5e9": round(d / (2 * 0.5e-9) / 1000.0 + sh, 1),
            "cal_HC_6p0Ma_ka": round((d / local_d_hc) * 6000.0 + sh, 1),
            "cal_HC_6p5Ma_ka": round((d / local_d_hc) * 6500.0 + sh, 1),
            "cal_HG_8p5Ma_ka": round((d / local_d_hg) * 8500.0 + sh, 1),
        }
    return out

ages_full = rescale_block("Full 34.3 kb", popB["full_34kb_all3arch"]["per10kb"], d_full["d_hc"], d_full["d_hg"])
ages_core = rescale_block("Core 19.3 kb (15-34.3 kb)", popB["core_19kb_all3arch"]["per10kb"], d_15_34["d_hc"], d_15_34["d_hg"])

for title, ag in [("Full 34.3 kb", ages_full), ("Core 19.3 kb", ages_core)]:
    print(f"  {title} (local d_HC={ag['local_d_hc']*100:.3f}%, ratio vs 1.23%={ag['ratio_vs_genome_1p23pct']}):")
    for p, v in ag["pairs"].items():
        print(f"    {p:10s}: uncal={v['uncal_ka_mu0p5e9']:6.1f} ka | HC(6.0Ma)={v['cal_HC_6p0Ma_ka']:6.1f} ka | HC(6.5Ma)={v['cal_HC_6p5Ma_ka']:6.1f} ka | HG(8.5Ma)={v['cal_HG_8p5Ma_ka']:6.1f} ka")

out = {
    "source": "Ensembl REST API EPO primates alignment (GRCh38, Homo sapiens / Pan troglodytes / Gorilla gorilla)",
    "bytes_downloaded": bytes_downloaded,
    "block_D": {"full_34kb": d_full, "sub_0_5kb": d_0_5, "sub_5_15kb": d_5_15, "sub_15_34kb_core": d_15_34},
    "ancestral_83_sites": anc_counts,
    "site_details": site_details,
    "flanks_20": flanks,
    "flanks_summary": {
        "n": len(flank_hc),
        "d_hc_mean": round(float(np.mean(flank_hc)), 6),
        "d_hc_median": round(float(np.median(flank_hc)), 6),
        "d_hc_min": round(float(np.min(flank_hc)), 6),
        "d_hc_max": round(float(np.max(flank_hc)), 6),
        "d_hg_mean": round(float(np.mean(flank_hg)), 6),
        "d_hg_median": round(float(np.median(flank_hg)), 6),
    },
    "chr10_random_30": rand_wins,
    "chr10_random_summary": {
        "n": len(rand_wins),
        "d_hc_mean": round(float(rand_hc.mean()), 6),
        "d_hc_median": round(float(np.median(rand_hc)), 6),
        "d_hc_iqr": [round(float(np.percentile(rand_hc, 25)), 6), round(float(np.percentile(rand_hc, 75)), 6)],
        "d_hg_mean": round(float(rand_hg.mean()), 6),
        "d_hg_median": round(float(np.median(rand_hg)), 6),
        "block_D_hc_percentile": round(pct_hc_chr10, 1),
        "block_D_hg_percentile": round(pct_hg_chr10, 1),
    },
    "genome_wide_ref_hc": genome_avg_hc,
    "scaled_ages": {"full_34kb": ages_full, "core_19kb": ages_core},
}
with open(RES + "check2_divergence_clock.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved check2_divergence_clock.json (bytes: {bytes_downloaded/1e6:.2f} MB)")
