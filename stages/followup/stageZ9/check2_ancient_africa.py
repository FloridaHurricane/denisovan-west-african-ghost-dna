# Stage Z9 Check 2: Open ancient African genomes at chr10 block D (83 D-tagging markers, 30 damage-safe transversions).
# Streams ONLY chr10:66,424,200-66,458,900 via HTTP range requests from ENA indexed BAMs.
# UNTESTED HYPOTHESIS WORK. Open data only, free local Python.
import os, sys, json, urllib.request, numpy as np, pysam
os.environ.setdefault("CURL_CA_BUNDLE", "/etc/ssl/certs/ca-certificates.crt")

Z9 = "/workspace/ghost-dna/followup/stageZ9/"
SC = Z9 + "scratch/bai/"
LOG = Z9 + "bytes_Z9.log"
os.makedirs(SC, exist_ok=True)
os.makedirs(Z9 + "results", exist_ok=True)

d_sites = json.load(open("/workspace/ghost-dna/followup/stageZ1/results/D_sites_hg19_hg38.json"))
TV_PAIRS = {("A","C"),("C","A"),("A","T"),("T","A"),("G","C"),("C","G"),("G","T"),("T","G")}
SITE_MAP = {}
for s in d_sites:
    p19 = int(s["hg19"])
    d_al = s["Dallele"].upper(); o_al = s["other"].upper()
    SITE_MAP[p19] = (d_al, o_al, (d_al, o_al) in TV_PAIRS)

S19, E19 = 66424408, 66458668

SAMPLES = [
    # East Africa
    {"id": "Mota_I5950", "name": "Mota (I5950 WGS)", "place": "Mota Cave, Ethiopia", "age_bp": "~4,470 BP", "study": "Llorente 2015 / Lipson 2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720082/I5950_new_WGS.1240k.bam"},
    {"id": "Kisese_I8821", "name": "Kisese II (I8821)", "place": "Kisese II, Tanzania", "age_bp": "~7,070 BP", "study": "Lipson 2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720083/I8821.1240k.bam"},
    # West-Central Africa (Shum Laka, Cameroon)
    {"id": "ShumLaka_I10871", "name": "Shum Laka I10871", "place": "Shum Laka, Cameroon", "age_bp": "~7,913 BP", "study": "Lipson 2020/2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720085/I10871_new_all.1240k.bam"},
    {"id": "ShumLaka_I10872", "name": "Shum Laka I10872", "place": "Shum Laka, Cameroon", "age_bp": "~7,771 BP", "study": "Lipson 2020/2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720086/I10872_new_all.1240k.bam"},
    {"id": "ShumLaka_I10873", "name": "Shum Laka I10873", "place": "Shum Laka, Cameroon", "age_bp": "~3,097 BP", "study": "Lipson 2020/2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720087/I10873_new_all.1240k.bam"},
    {"id": "ShumLaka_I10874", "name": "Shum Laka I10874", "place": "Shum Laka, Cameroon", "age_bp": "~3,135 BP", "study": "Lipson 2020/2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720088/I10874_new_all.1240k.bam"},
    # South-Central Africa (Malawi)
    {"id": "Malawi_I4426", "name": "Fingira (I4426)", "place": "Fingira Rockshelter, Malawi", "age_bp": "~2,408 BP", "study": "Lipson 2022 (PRJEB49291)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720092/I4426_new_all.1240k.bam"},
    # Southern Africa (Skoglund 2017 shotgun + Schlebusch 2017 additional)
    {"id": "Skog_I9028", "name": "St Helena Bay (I9028 SG)", "place": "South Africa (Western Cape)", "age_bp": "~2,240 BP", "study": "Skoglund 2017 (PRJEB21878)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2122253/I9028.SG.bam"},
    {"id": "Skog_I9133", "name": "Faraoskop (I9133 SG)", "place": "South Africa (Western Cape)", "age_bp": "~2,000 BP", "study": "Skoglund 2017 (PRJEB21878)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2122255/I9133.SG.bam"},
    {"id": "Skog_I9134", "name": "Kasteelberg (I9134 SG)", "place": "South Africa (Western Cape)", "age_bp": "~1,200 BP", "study": "Skoglund 2017 (PRJEB21878)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2122257/I9134.SG.bam"},
    {"id": "Champagne_cha001", "name": "Champagne Castle (cha001)", "place": "Drakensberg, South Africa", "age_bp": "~355 BP", "study": "Schlebusch 2017 (PRJEB22660)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2126379/cha001-dr_90perc_libr_160426.merge.hs37d5.fa.bam"},
    {"id": "Doonside_doo001", "name": "Doonside (doo001)", "place": "KwaZulu-Natal, South Africa", "age_bp": "~2,039 BP", "study": "Schlebusch 2017 (PRJEB22660)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2126372/doo001_90perc_libr_160427.merge.hs37d5.fa.bam"},
    # North Africa (Morocco / Libya / Tunisia)
    {"id": "Morocco_oub002", "name": "Ifri Ouberrid (oub002)", "place": "Ifri Ouberrid, Morocco", "age_bp": "~7,569 BP", "study": "Simoes 2023 (PRJEB59008)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR108/ERR10867581/oub002_dr_90perc_291018.merge.hs37d5.fa.bam"},
    {"id": "Morocco_skh001", "name": "Skhirat-Rouazi (skh001)", "place": "Skhirat-Rouazi, Morocco", "age_bp": "~6,355 BP", "study": "Simoes 2023 (PRJEB59008)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR108/ERR10867587/skh001_dr_90perc_150519.merge.hs37d5.fa.bam"},
    {"id": "Morocco_ktg005", "name": "Kaf Taht el-Ghar (ktg005)", "place": "Kaf Taht el-Ghar, Morocco", "age_bp": "~7,368 BP", "study": "Simoes 2023 (PRJEB59008)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR108/ERR10867584/ktg005_dr_90perc_261018.merge.hs37d5.fa.bam"},
    {"id": "Tunisia_R11746", "name": "Kerkouene Punic (R11746)", "place": "Kerkouene, Tunisia (sub-Saharan outlier)", "age_bp": "~2,485 BP", "study": "Moots 2023 (PRJEB49419)",
     "bam": "https://ftp.sra.ebi.ac.uk/vol1/run/ERR953/ERR9539085/11746.bam"},
]

def log_bytes(n, tag):
    with open(LOG, "a") as f:
        f.write(f"{n}\t{tag}\tena_bam\n")

def call_status(sites_cov, d_all, o_all, tv_cov, d_tv, o_tv):
    tot_all = d_all + o_all
    tot_tv = d_tv + o_tv
    if sites_cov < 5 or tot_all < 8:
        return "unclear (too few reads)"
    # Prefer transversions if >= 10 reads, else all sites
    if tot_tv >= 10:
        frac = d_tv / tot_tv
        n_used = tot_tv
    else:
        frac = d_all / tot_all
        n_used = tot_all
    if frac >= 0.80:
        return "D (both copies)" if n_used >= 20 else "D (likely)"
    elif frac >= 0.25:
        return "D (one copy)" if n_used >= 15 else "D (possible one copy)"
    elif frac <= 0.10:
        return "ordinary (no D)"
    else:
        return "unclear"

results = []
for s in SAMPLES:
    sid = s["id"]
    bai_local = SC + f"{sid}.bam.bai"
    try:
        if not os.path.exists(bai_local):
            req = urllib.request.Request(s["bam"] + ".bai", headers={"User-Agent": "GhostDNA-research/1.0"})
            with urllib.request.urlopen(req, timeout=60) as resp:
                raw = resp.read()
            open(bai_local, "wb").write(raw)
            log_bytes(len(raw), f"bai_{sid}")
        bam = pysam.AlignmentFile(s["bam"], "rb", index_filename=bai_local)
        contig = "10" if "10" in bam.references else ("chr10" if "chr10" in bam.references else None)
        if contig is None:
            raise RuntimeError(f"chr10 not in contigs ({bam.references[:5]})")
        site_counts = {}  # p19 -> [d, o, other]
        n_reads = 0
        for read in bam.fetch(contig, S19 - 200, E19 + 200):
            if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_qcfail:
                continue
            if read.mapping_quality < 20: continue
            n_reads += 1
            seq = read.query_sequence; quals = read.query_qualities
            if seq is None or quals is None: continue
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                p1 = rpos + 1
                if p1 in SITE_MAP and quals[qpos] >= 20:
                    b = seq[qpos].upper()
                    d_al, o_al, is_tv = SITE_MAP[p1]
                    arr = site_counts.setdefault(p1, [0, 0, 0])
                    if b == d_al: arr[0] += 1
                    elif b == o_al: arr[1] += 1
                    else: arr[2] += 1
        bam.close()
        log_bytes(n_reads * 65 + 65536, f"bam_range_{sid}")

        sites_cov = len(site_counts)
        d_all = sum(v[0] for v in site_counts.values())
        o_all = sum(v[1] for v in site_counts.values())
        oth_all = sum(v[2] for v in site_counts.values())
        tv_cov = sum(1 for p in site_counts if SITE_MAP[p][2])
        d_tv = sum(v[0] for p, v in site_counts.items() if SITE_MAP[p][2])
        o_tv = sum(v[1] for p, v in site_counts.items() if SITE_MAP[p][2])
        oth_tv = sum(v[2] for p, v in site_counts.items() if SITE_MAP[p][2])
        call = call_status(sites_cov, d_all, o_all, tv_cov, d_tv, o_tv)
        row = {
            **{k: s[k] for k in ("id", "name", "place", "age_bp", "study")},
            "status": "ok", "reads_in_region": n_reads,
            "sites_cov_83": sites_cov, "d_reads_all": d_all, "ord_reads_all": o_all, "other_reads_all": oth_all,
            "tv_cov_30": tv_cov, "d_reads_tv": d_tv, "ord_reads_tv": o_tv, "other_reads_tv": oth_tv,
            "d_frac_all": round(100 * d_all / max(1, d_all + o_all), 1),
            "d_frac_tv": round(100 * d_tv / max(1, d_tv + o_tv), 1),
            "call": call,
        }
        results.append(row)
        print(f"{sid:18s} | cov={sites_cov:2d}/83 (TV {tv_cov:2d}/30) | ALL D={d_all:4d} Ord={o_all:4d} ({row['d_frac_all']:5.1f}%) | TV D={d_tv:3d} Ord={o_tv:3d} ({row['d_frac_tv']:5.1f}%) | {call}", flush=True)
    except Exception as ex:
        results.append({"id": sid, "name": s["name"], "status": "err", "err": str(ex)[:200]})
        print(f"{sid:18s} | ERR: {ex}", flush=True)

json.dump(results, open(Z9 + "results/check2_ancient_africa.json", "w"), indent=2)
print("Saved check2_ancient_africa.json", flush=True)
