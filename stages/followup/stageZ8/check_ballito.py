# Stage Z8 Step 3: Check Ballito Bay A (~1,900 BP South Africa, ERR2126376, Schlebusch et al. 2017 Science)
# at all 11 Stage Z8 candidate blocks. Downloads .bai ONCE (~8.97 MB) + tiny region slices (~2-3 MB total).
# UNTESTED HYPOTHESIS WORK. Open data only.
import os, sys, json, time, collections, urllib.request, pysam

Z8 = "/workspace/ghost-dna/followup/stageZ8/"
SC = Z8 + "scratch/"
LOG = Z8 + "bytes_Z8.log"

URL = "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2126376/baa001-dr_90perc_libr_160609.merge.hs37d5.fa.bam"
BAI_LOCAL = SC + "baa001.bam.bai"

def log_bytes(n, tag, src="ena_bam"):
    with open(LOG, "a") as f:
        f.write(f"{n}\t{tag}\t{src}\n")

if not os.path.exists(BAI_LOCAL):
    t0 = time.time()
    req = urllib.request.Request(URL + ".bai", headers={"User-Agent": "GhostDNA-research/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        data = resp.read()
    open(BAI_LOCAL, "wb").write(data)
    log_bytes(len(data), "ballito_bai", "ena_bai")
    print(f"Downloaded Ballito Bay A .bai: {len(data)/1e6:.2f} MB ({time.time()-t0:.1f}s)", flush=True)

clock = json.load(open(Z8 + "results/clock_summary.json"))
af = pysam.AlignmentFile(URL, "rb", index_filename=BAI_LOCAL)

out = {}
for row in clock:
    cid = row["id"]
    if row.get("status") != "ok": continue
    diag = json.load(open(Z8 + f"results/diag_{cid}.json"))
    if not diag:
        out[cid] = {"n_diag": 0, "sites_cov": 0, "blk_reads": 0, "ord_reads": 0, "call": "no diagnostic sites"}
        continue
    ch = str(row["ch"])
    lo = min(d["hg19"] for d in diag) - 1
    hi = max(d["hg19"] for d in diag)
    d19 = {d["hg19"]: d for d in diag}

    t0 = time.time()
    vo0 = vo1 = None; nreads = 0
    for rd in af.fetch(ch, max(0, lo - 100), hi + 100):
        nreads += 1; v = af.tell()
        if vo0 is None: vo0 = v
        vo1 = v
    est = ((vo1 >> 16) - (vo0 >> 16) + 140000) if vo0 is not None else 0
    log_bytes(est + 30000, f"ballito_{cid}", "ena_bam_est")

    obs_blk = 0; obs_ord = 0; obs_oth = 0; cov_sites = 0; blk_sites = 0
    for col in af.pileup(ch, lo, hi, truncate=True, min_base_quality=20, min_mapping_quality=20, stepper="all", max_depth=1000):
        p = col.reference_pos + 1
        if p not in d19: continue
        s = d19[p]; c = collections.Counter()
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None: continue
            c[pr.alignment.query_sequence[pr.query_position].upper()] += 1
        nb = c.get(s["blk_base"], 0); no = c.get(s["ord_base"], 0)
        nx = sum(v for k, v in c.items() if k not in (s["blk_base"], s["ord_base"]))
        if nb + no > 0:
            cov_sites += 1
            if nb > 0: blk_sites += 1
        obs_blk += nb; obs_ord += no; obs_oth += nx

    tot = obs_blk + obs_ord
    frac = obs_blk / tot if tot > 0 else 0.0
    if cov_sites < 3 or tot < 10:
        call = "low coverage"
    elif frac >= 0.80:
        call = "carries block (2 copies)"
    elif frac >= 0.25:
        call = "carries block (1 copy)"
    elif frac <= 0.05:
        call = "no block (ordinary)"
    else:
        call = "mixed/partial"

    out[cid] = {
        "n_diag": len(diag), "sites_cov": cov_sites, "sites_with_blk": blk_sites,
        "blk_reads": obs_blk, "ord_reads": obs_ord, "oth_reads": obs_oth,
        "blk_frac": round(frac, 4), "call": call, "est_bytes": est + 30000,
    }
    print(f"[{cid:10s}] diag={len(diag):3d} cov={cov_sites:3d} | blk={obs_blk:4d} ord={obs_ord:4d} ({frac*100:5.1f}%) -> {call} ({time.time()-t0:.1f}s)", flush=True)

af.close()
json.dump(out, open(Z8 + "results/ballito_summary.json", "w"), indent=2)

# Sum exact bytes_Z8.log
tot_b = 0
for line in open(LOG):
    parts = line.strip().split("\t")
    if parts:
        try: tot_b += int(parts[0])
        except: pass
print(f"\nDONE Step 3. Cumulative bytes_Z8.log: {tot_b} ({tot_b/1e6:.2f} MB)", flush=True)
