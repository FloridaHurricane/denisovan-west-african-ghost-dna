#!/usr/bin/env python3
"""Stage Z10 Check 3: Rarely-shuffled spot (HapMap II GRCh37 chr10 & genome-wide
recombination map, UCSC deCODE/1000G recomb tracks, plus Tajima's D / pi / theta_W
in YRI & AFR from 1000G Phase 3 for Block D, flanks, and 30 random chr10 windows).
UNTESTED HYPOTHESIS WORK. Open data only, free local Python (<=2 threads).
"""
import os, sys, json, math, zipfile, subprocess, urllib.request
import numpy as np

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"

Z10 = "/workspace/ghost-dna/stageZ10/"
SC = Z10 + "scratch/"
RES = Z10 + "results/"
os.makedirs(SC, exist_ok=True)
os.makedirs(RES, exist_ok=True)

HG19_S, HG19_E = 66424408, 66458668
WIN = HG19_E - HG19_S  # 34,260 bp
bytes_downloaded = 0

def download_file(url, dst):
    global bytes_downloaded
    subprocess.run(["curl", "-sL", "-m", "120", "--retry", "2", "-o", dst, url], check=True)
    sz = os.path.getsize(dst)
    bytes_downloaded += sz
    return sz

print("=== 3A. HapMap II GRCh37 genetic map (chr10 & all 22 autosomes) ===")
map_zip = SC + "plink.GRCh37.map.zip"
sz = download_file("https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip", map_zip)
print(f"  Downloaded plink.GRCh37.map.zip ({sz/1e6:.2f} MB)")

def load_plink_map(zf, chrom):
    # Find member matching chr{chrom}
    names = zf.namelist()
    target = [n for n in names if f"chr{chrom}." in n and n.endswith(".map")]
    assert target, f"chr{chrom} not found in {names[:5]}"
    pos = []; cm = []
    with zf.open(target[0]) as f:
        for line in f:
            parts = line.decode("utf-8").split()
            if len(parts) >= 4:
                cm.append(float(parts[2]))
                pos.append(int(parts[3]))
    return np.array(pos, dtype=np.int64), np.array(cm, dtype=np.float64)

def rate_cm_mb(pos, cm, a, b):
    """Interpolated recombination rate (cM/Mb) across [a, b]."""
    ca = float(np.interp(a, pos, cm))
    cb = float(np.interp(b, pos, cm))
    return (cb - ca) / ((b - a) / 1e6), (cb - ca)

all_genome_rates = []
chr10_rates = []
chr10_profile = []
block_D_recomb = {}

with zipfile.ZipFile(map_zip) as zf:
    for ch in range(1, 23):
        pos, cm = load_plink_map(zf, ch)
        # Non-overlapping 34,260-bp windows across mapped range (skip big gaps > 500 kb like centromeres)
        pmin, pmax = int(pos[0]), int(pos[-1])
        starts = np.arange(pmin, pmax - WIN, WIN, dtype=np.int64)
        ends = starts + WIN
        # Filter out windows falling inside >500 kb marker gaps (centromeres/heterochromatin)
        idx = np.searchsorted(pos, starts)
        idx = np.clip(idx, 1, len(pos) - 1)
        gap_before = pos[idx] - pos[idx - 1]
        valid = gap_before < 500_000
        ca = np.interp(starts[valid], pos, cm)
        cb = np.interp(ends[valid], pos, cm)
        rates = (cb - ca) / (WIN / 1e6)
        all_genome_rates.append(rates)

        if ch == 10:
            chr10_rates = rates
            r_D, cm_D = rate_cm_mb(pos, cm, HG19_S, HG19_E)
            # Sub-windows & flanks
            r_50k, _ = rate_cm_mb(pos, cm, HG19_S - 50_000, HG19_E + 50_000)
            r_100k, _ = rate_cm_mb(pos, cm, HG19_S - 100_000, HG19_E + 100_000)
            r_250k, _ = rate_cm_mb(pos, cm, HG19_S - 250_000, HG19_E + 250_000)
            r_500k, _ = rate_cm_mb(pos, cm, HG19_S - 500_000, HG19_E + 500_000)
            r_left100, _ = rate_cm_mb(pos, cm, HG19_S - 100_000, HG19_S)
            r_right100, _ = rate_cm_mb(pos, cm, HG19_E, HG19_E + 100_000)
            # Map points directly inside D
            in_D_mask = (pos >= HG19_S) & (pos <= HG19_E)
            block_D_recomb = {
                "rate_cM_per_Mb": round(r_D, 5),
                "genetic_length_cM": round(cm_D, 6),
                "map_markers_in_D": int(in_D_mask.sum()),
                "flank_pm50kb_cM_per_Mb": round(r_50k, 5),
                "flank_pm100kb_cM_per_Mb": round(r_100k, 5),
                "flank_pm250kb_cM_per_Mb": round(r_250k, 5),
                "flank_pm500kb_cM_per_Mb": round(r_500k, 5),
                "left_100kb_cM_per_Mb": round(r_left100, 5),
                "right_100kb_cM_per_Mb": round(r_right100, 5),
            }
            # Profile across +-500 kb in 25-kb bins
            for b0 in range(HG19_S - 500_000, HG19_E + 500_000, 25_000):
                rb, _ = rate_cm_mb(pos, cm, b0, b0 + 25_000)
                chr10_profile.append({"start_hg19": b0, "end_hg19": b0 + 25_000, "rate_cM_per_Mb": round(rb, 5)})

os.remove(map_zip)  # clean scratch immediately

genome_rates = np.concatenate(all_genome_rates)
pct_chr10 = float(np.mean(chr10_rates <= block_D_recomb["rate_cM_per_Mb"]) * 100.0)
pct_genome = float(np.mean(genome_rates <= block_D_recomb["rate_cM_per_Mb"]) * 100.0)
# Also percentile of +-100 kb window (234 kb)
block_D_recomb["chr10_percentile"] = round(pct_chr10, 2)
block_D_recomb["genome_autosomal_percentile"] = round(pct_genome, 2)
block_D_recomb["chr10_mean_cM_per_Mb"] = round(float(np.mean(chr10_rates)), 4)
block_D_recomb["chr10_median_cM_per_Mb"] = round(float(np.median(chr10_rates)), 4)
block_D_recomb["genome_mean_cM_per_Mb"] = round(float(np.mean(genome_rates)), 4)
block_D_recomb["genome_median_cM_per_Mb"] = round(float(np.median(genome_rates)), 4)
block_D_recomb["n_chr10_windows"] = int(len(chr10_rates))
block_D_recomb["n_genome_windows"] = int(len(genome_rates))

print(f"  Block D HapMap II GRCh37: rate = {block_D_recomb['rate_cM_per_Mb']:.4f} cM/Mb ({block_D_recomb['genetic_length_cM']:.5f} cM across 34.3 kb, {block_D_recomb['map_markers_in_D']} markers)")
print(f"  Percentiles: {pct_chr10:.1f}th on chr10 (mean={block_D_recomb['chr10_mean_cM_per_Mb']}, med={block_D_recomb['chr10_median_cM_per_Mb']}), {pct_genome:.1f}th genome-wide (mean={block_D_recomb['genome_mean_cM_per_Mb']}, med={block_D_recomb['genome_median_cM_per_Mb']})")
print(f"  Flanks: ±50kb={block_D_recomb['flank_pm50kb_cM_per_Mb']:.4f}, ±100kb={block_D_recomb['flank_pm100kb_cM_per_Mb']:.4f} (L={block_D_recomb['left_100kb_cM_per_Mb']:.4f}, R={block_D_recomb['right_100kb_cM_per_Mb']:.4f}), ±250kb={block_D_recomb['flank_pm250kb_cM_per_Mb']:.4f}, ±500kb={block_D_recomb['flank_pm500kb_cM_per_Mb']:.4f}")

print("\n=== 3B. UCSC deCODE / 1000G recombination tracks cross-check (hg19) ===")
ucsc_recomb = {}
for trk in ["recombRate", "recomb1000GAvg"]:
    try:
        u = f"https://api.genome.ucsc.edu/getData/track?genome=hg19;track={trk};chrom=chr10;start={HG19_S-500_000};end={HG19_E+500_000}"
        req = urllib.request.Request(u, headers={"User-Agent": "GhostDNA-Z10/1.0"})
        with urllib.request.urlopen(req, timeout=20) as r:
            raw = r.read(); bytes_downloaded += len(raw)
            j = json.loads(raw.decode())
            rows = j.get(trk, [])
            ucsc_recomb[trk] = {"ok": True, "n_rows": len(rows), "sample": rows[:3]}
            if trk == "recombRate" and rows:
                for row in rows:
                    if row.get("chromStart", 0) <= HG19_S and row.get("chromEnd", 0) >= HG19_E:
                        ucsc_recomb[trk]["overlapping_block_D"] = row
                print(f"  UCSC {trk}: n={len(rows)}, overlapping={ucsc_recomb[trk].get('overlapping_block_D')}")
            else:
                print(f"  UCSC {trk}: n={len(rows)}")
    except Exception as e:
        ucsc_recomb[trk] = {"ok": False, "error": str(e)}
        print(f"  UCSC {trk}: {e}")

print("\n=== 3C. Tajima's D, pi, theta_W in YRI & AFR (1000G Phase 3 chr10) ===")
import pysam

panel_fn = SC + "1000g_panel.txt"
download_file("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel", panel_fn)
yri_set = set(); afr_set = set()
with open(panel_fn) as f:
    next(f)
    for line in f:
        p = line.strip().split("\t")
        if len(p) >= 3:
            if p[1] == "YRI": yri_set.add(p[0])
            if p[2] == "AFR": afr_set.add(p[0])
os.remove(panel_fn)

vcf_url = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr10.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
tbi_fn = SC + "chr10.vcf.gz.tbi"
download_file(vcf_url + ".tbi", tbi_fn)

# Use pysam.TabixFile on remote VCF with local .tbi (pysam streams only the requested byte ranges!)
tbx = pysam.TabixFile(vcf_url, index=tbi_fn)
hdr = [l for l in tbx.header if l.startswith("#CHROM")][0].split("\t")
samples = hdr[9:]
yri_idx = [i for i, s in enumerate(samples) if s in yri_set]
afr_idx = [i for i, s in enumerate(samples) if s in afr_set]
print(f"  1000G Phase 3 panel: YRI={len(yri_idx)} ({len(yri_idx)*2} haps), AFR={len(afr_idx)} ({len(afr_idx)*2} haps)")

def tajimas_d(acs, n_haps, L):
    """Exact Tajima's D, nucleotide diversity pi (per bp), Watterson's theta_W (per bp)."""
    acs = [c for c in acs if 0 < c < n_haps]
    S = len(acs)
    if S < 2:
        return {"S": S, "pi_per_10kb": 0.0, "thetaW_per_10kb": 0.0, "tajima_D": None}
    pi_sum = sum(2.0 * c * (n_haps - c) / (n_haps * (n_haps - 1.0)) for c in acs)
    a1 = sum(1.0 / i for i in range(1, n_haps))
    a2 = sum(1.0 / (i * i) for i in range(1, n_haps))
    b1 = (n_haps + 1.0) / (3.0 * (n_haps - 1.0))
    b2 = 2.0 * (n_haps * n_haps + n_haps + 3.0) / (9.0 * n_haps * (n_haps - 1.0))
    c1 = b1 - 1.0 / a1
    c2 = b2 - (n_haps + 2.0) / (a1 * n_haps) + a2 / (a1 * a1)
    e1 = c1 / a1
    e2 = c2 / (a1 * a1 + a2)
    theta_w = S / a1
    var_d = e1 * S + e2 * S * (S - 1.0)
    td = (pi_sum - theta_w) / math.sqrt(var_d) if var_d > 0 else None
    return {
        "S": S,
        "pi_per_10kb": round(pi_sum / L * 10000.0, 4),
        "thetaW_per_10kb": round(theta_w / L * 10000.0, 4),
        "tajima_D": round(td, 4) if td is not None else None,
    }

def window_sfs(chrom, start, end):
    y_acs = []; a_acs = []
    for line in tbx.fetch(chrom, start - 1, end):
        f = line.split("\t")
        if len(f[3]) != 1 or len(f[4]) != 1:  # biallelic SNPs only
            continue
        if f[3] not in "ACGT" or f[4] not in "ACGT":
            continue
        # Count alt alleles in YRI and AFR
        yc = 0
        for i in yri_idx:
            gt = f[9 + i]
            if gt[0] == "1": yc += 1
            if gt[2] == "1": yc += 1
        ac = 0
        for i in afr_idx:
            gt = f[9 + i]
            if gt[0] == "1": ac += 1
            if gt[2] == "1": ac += 1
        y_acs.append(yc)
        a_acs.append(ac)
    L = end - start + 1
    return {
        "start": start, "end": end,
        "YRI": tajimas_d(y_acs, len(yri_idx) * 2, L),
        "AFR": tajimas_d(a_acs, len(afr_idx) * 2, L),
    }

sfs_D = window_sfs("10", HG19_S, HG19_E)
print(f"  Block D: YRI S={sfs_D['YRI']['S']}, pi={sfs_D['YRI']['pi_per_10kb']}/10kb, Tajima's D={sfs_D['YRI']['tajima_D']} | AFR S={sfs_D['AFR']['S']}, pi={sfs_D['AFR']['pi_per_10kb']}/10kb, Tajima's D={sfs_D['AFR']['tajima_D']}")

# 10 flanking windows (5 left, 5 right)
sfs_flanks = []
for k in list(range(-5, 0)) + list(range(1, 6)):
    ws = HG19_S + k * WIN
    r = window_sfs("10", ws, ws + WIN - 1)
    r["offset_idx"] = k
    sfs_flanks.append(r)

# 30 random chr10 windows (hg19)
rng = np.random.default_rng(20261217)
rcands = []
while len(rcands) < 30:
    p = int(rng.integers(3_000_000, 131_000_000))
    if 38_000_000 <= p <= 44_000_000 or abs(p - HG19_S) < 500_000:
        continue
    rcands.append(p)
rcands.sort()

sfs_rand = []
for p in rcands:
    r = window_sfs("10", p, p + WIN - 1)
    if r["YRI"]["tajima_D"] is not None:
        sfs_rand.append(r)

tbx.close()
os.remove(tbi_fn)

yri_rand_td = np.array([w["YRI"]["tajima_D"] for w in sfs_rand])
afr_rand_td = np.array([w["AFR"]["tajima_D"] for w in sfs_rand])
yri_rand_pi = np.array([w["YRI"]["pi_per_10kb"] for w in sfs_rand])
afr_rand_pi = np.array([w["AFR"]["pi_per_10kb"] for w in sfs_rand])

yri_td_pct = float(np.mean(yri_rand_td <= sfs_D["YRI"]["tajima_D"]) * 100.0)
afr_td_pct = float(np.mean(afr_rand_td <= sfs_D["AFR"]["tajima_D"]) * 100.0)
yri_pi_pct = float(np.mean(yri_rand_pi <= sfs_D["YRI"]["pi_per_10kb"]) * 100.0)
afr_pi_pct = float(np.mean(afr_rand_pi <= sfs_D["AFR"]["pi_per_10kb"]) * 100.0)

print(f"  Chr10 random (n={len(sfs_rand)}): YRI Tajima's D mean={yri_rand_td.mean():.3f} (med={np.median(yri_rand_td):.3f}), Block D={sfs_D['YRI']['tajima_D']} ({yri_td_pct:.1f}th pct)")
print(f"  Chr10 random (n={len(sfs_rand)}): AFR Tajima's D mean={afr_rand_td.mean():.3f} (med={np.median(afr_rand_td):.3f}), Block D={sfs_D['AFR']['tajima_D']} ({afr_td_pct:.1f}th pct)")
print(f"  Chr10 random (n={len(sfs_rand)}): YRI pi mean={yri_rand_pi.mean():.2f}/10kb, Block D={sfs_D['YRI']['pi_per_10kb']} ({yri_pi_pct:.1f}th pct)")

out = {
    "sources": [
        "HapMap II GRCh37 genetic map (International HapMap Consortium 2007; Beagle plink.GRCh37.map.zip)",
        "UCSC hg19 recombRate (deCODE / Kong et al.) and recomb1000GAvg tracks",
        "1000 Genomes Project Phase 3 v5b chr10 VCF (The 1000 Genomes Project Consortium 2015)",
        "Stage W BetaScan top-1% scores (Siewert & Voight 2017, doi:10.5281/zenodo.7842399)",
    ],
    "bytes_downloaded_direct": bytes_downloaded,
    "hapmap_GRCh37": block_D_recomb,
    "chr10_recomb_profile_25kb": chr10_profile,
    "ucsc_recomb_crosscheck": ucsc_recomb,
    "selection_1000G": {
        "block_D": sfs_D,
        "flanks_10": sfs_flanks,
        "chr10_random_30": sfs_rand,
        "summary": {
            "n_random": len(sfs_rand),
            "YRI_rand_tajimaD_mean": round(float(yri_rand_td.mean()), 4),
            "YRI_rand_tajimaD_median": round(float(np.median(yri_rand_td)), 4),
            "YRI_blockD_tajimaD_pct": round(yri_td_pct, 1),
            "AFR_rand_tajimaD_mean": round(float(afr_rand_td.mean()), 4),
            "AFR_rand_tajimaD_median": round(float(np.median(afr_rand_td)), 4),
            "AFR_blockD_tajimaD_pct": round(afr_td_pct, 1),
            "YRI_rand_pi_mean": round(float(yri_rand_pi.mean()), 4),
            "YRI_blockD_pi_pct": round(yri_pi_pct, 1),
            "AFR_rand_pi_mean": round(float(afr_rand_pi.mean()), 4),
            "AFR_blockD_pi_pct": round(afr_pi_pct, 1),
        },
        "stageW_betascan_cited": {
            "chr10_D_tract_top1pct_hits_26pops": 0,
            "chr10_66p35_66p65Mb_top1pct_hits_26pops": 0,
        },
    },
}
with open(RES + "check3_recomb_selection.json", "w") as f:
    json.dump(out, f, indent=2)
print(f"\nSaved check3_recomb_selection.json (direct bytes: {bytes_downloaded/1e6:.2f} MB)")
