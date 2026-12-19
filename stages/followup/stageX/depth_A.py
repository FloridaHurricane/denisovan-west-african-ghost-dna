# Stage X part A (UNTESTED-HYPOTHESIS WORK): 30x CRAM slices for 20 YRI/LWK samples at hg38 chr10:64,564,651-64,798,911 (D tract 64,664,651-64,698,911 +-100 kb).
# Exact byte accounting: .crai + only the needed CRAM containers are fetched by HTTP range into a SPARSE local copy of the CRAM, which pysam then reads
# with the local .crai. Reference: UCSC hg38 chr10 window padded with N. Bytes logged to bytes_X.log.
import sys, os, gzip, json, gc, time, collections
import numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
X = "/workspace/ghost-dna/followup/stageX/"; SC = X + "scratch/"; L.LOG = X + "bytes_X.log"; L.LIMIT = 0.16e9
os.environ["REF_PATH"] = "/nonexistent"; os.environ["REF_CACHE"] = "/nonexistent"
CHR, R0, R1, T0, T1 = "chr10", 64564651, 64798911, 64664651, 64698911; CHRLEN = 133797422; WIN0, WIN1 = 64480000, 64880000
CHR10_ID = 9
def ref():
    f = SC + "ref/chr10_window.fa"
    if os.path.exists(f + ".fai"): return f
    os.makedirs(SC + "ref", exist_ok=True)
    u = "https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr10;start=%d;end=%d" % (WIN0, WIN1)
    j = json.loads(L.http(u, tag="ucsc_ref_window")); dna = j["dna"].upper().encode(); assert len(dna) == WIN1 - WIN0, len(dna)
    seq = bytearray(b"N" * CHRLEN); seq[WIN0:WIN1] = dna
    with open(f, "wb") as o:
        o.write(b">chr10\n")
        for i in range(0, CHRLEN, 60): o.write(seq[i:i + 60]); o.write(b"\n")
    open(f + ".fai", "w").write("chr10\t%d\t7\t60\t61\n" % CHRLEN); return f
def get_slices(row):
    s = row["sample"]; url = row["path"].replace("ftp://", "https://"); cf = SC + "cram/%s.cram" % s; os.makedirs(SC + "cram", exist_ok=True)
    cr = cf + ".crai"
    if not os.path.exists(cr):
        for att in range(4):
            b = L.http(url + ".crai", tag="crai_" + s)
            if b[:2] == b"\x1f\x8b": open(cr, "wb").write(b); break
            time.sleep(20 * (att + 1))
        else: raise RuntimeError("crai for %s not gzip after 4 tries (first bytes %r)" % (s, b[:20]))
    c = pd.read_csv(cr, sep="\t", header=None, compression="gzip", names=["seq", "start", "span", "cont", "slice_off", "slice_size"])
    allc = np.array(sorted(c.cont.unique())); c10 = c[c.seq == CHR10_ID]
    assert c10.start.max() > 133_000_000 and c10.start.max() < 133_800_000, c10.start.max()
    m = (c10.start <= R1) & (c10.start + c10.span >= R0); sel = c10[m].sort_values("cont")
    conts = sorted(set(sel.cont))
    # include next container after the last one (htslib peeks at its header)
    ranges = []
    for co in conts:
        nxt = allc[np.searchsorted(allc, co, "right")] if np.searchsorted(allc, co, "right") < len(allc) else None; ranges.append((int(co), int(nxt) - 1))
    last_next = ranges[-1][1] + 1; i = np.searchsorted(allc, last_next); ranges.append((int(last_next), int(allc[i + 1]) - 1 if i + 1 < len(allc) else int(last_next) + 100000))
    return url, cf, int(allc.min()), ranges, int(sel.start.min()), int((sel.start + sel.span).max()), int(len(sel))
def build_sparse(row):
    url, cf, hdr_end, ranges, smin, smax, nsl = get_slices(row); s = row["sample"]
    if os.path.exists(cf): os.remove(cf)
    import subprocess
    size = None
    for _ in range(4):
        hd = subprocess.run(["curl", "-sIL", "-m", "60", url], capture_output=True, text=True).stdout.lower()
        v = [l.split(":")[1].strip() for l in hd.split(chr(10)) if l.startswith("content-length")]
        if v: size = int(v[-1]); break
        time.sleep(3)
    if size is None:
        h2 = subprocess.run(["curl", "-s", "-D", "-", "-o", "/dev/null", "-r", "0-0", "-m", "60", url], capture_output=True, text=True).stdout.lower()
        size = int([l.split("/")[1].strip() for l in h2.split(chr(10)) if l.startswith("content-range")][-1])
    fd = open(cf, "wb"); fd.truncate(size); b = L.http(url, size - 38, size - 1, "cram_eof_" + s); fd.seek(size - 38); fd.write(b)
    b = L.http(url, 0, hdr_end - 1, "cramhdr_" + s); fd.seek(0); fd.write(b)
    for a, e in ranges:
        e = min(e, size - 39)
        if e < a: continue
        b = L.http(url, a, e, "cramcont_" + s); fd.seek(a); fd.write(b)
    fd.close(); return dict(hdr_bytes=hdr_end, n_slices=nsl, slice_span=[smin, smax], n_ranges=len(ranges), bytes=hdr_end + sum(e - a + 1 for a, e in ranges))
def metrics(row, reffa):
    import pysam
    s = row["sample"]; cf = SC + "cram/%s.cram" % s
    bam = pysam.AlignmentFile(cf, "rc", reference_filename=reffa, index_filename=cf + ".crai")
    n = R1 - R0 + 1; dep = {k: np.zeros(n + 1, np.int32) for k in ("all", "mq20", "mq0", "dup")}
    nb = (n + 999) // 1000
    keys = ["n", "mq0", "mq_lt20", "mq_sum", "clip", "clipbases", "bases", "paired", "disc", "mate_unm", "mate_other", "mate_far", "sa", "nm", "aligned", "dupn"]
    M = {k: np.zeros(nb, np.float64) for k in keys}
    for r in bam.fetch(CHR, R0, R1 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        p = r.reference_start
        if p < R0 or p > R1: pass
        b = (min(max(p, R0), R1) - R0) // 1000
        if r.is_duplicate:
            M["dupn"][b] += 1
            for a, e in r.get_blocks():
                a = max(a, R0) - R0; e = min(e, R1 + 1) - R0
                if e > a: dep["dup"][a] += 1; dep["dup"][e] -= 1
            continue
        mq = r.mapping_quality; M["n"][b] += 1; M["mq_sum"][b] += mq; M["mq0"][b] += mq == 0; M["mq_lt20"][b] += mq < 20
        cig = r.cigartuples or []; sc = sum(l for op, l in cig if op in (4, 5)); M["clip"][b] += sc > 0; M["clipbases"][b] += sc; M["bases"][b] += r.query_length or 0
        M["sa"][b] += r.has_tag("SA")
        if r.is_paired:
            M["paired"][b] += 1
            if r.mate_is_unmapped: M["mate_unm"][b] += 1
            else:
                if r.next_reference_id != r.reference_id: M["mate_other"][b] += 1
                elif abs(r.template_length) > 1000 or (r.is_reverse == r.mate_is_reverse): M["mate_far"][b] += 1
                if not r.is_proper_pair: M["disc"][b] += 1
        try: M["nm"][b] += r.get_tag("NM")
        except KeyError: pass
        M["aligned"][b] += r.query_alignment_length
        for a, e in r.get_blocks():
            a = max(a, R0) - R0; e = min(e, R1 + 1) - R0
            if e > a:
                dep["all"][a] += 1; dep["all"][e] -= 1
                if mq >= 20: dep["mq20"][a] += 1; dep["mq20"][e] -= 1
                if mq == 0: dep["mq0"][a] += 1; dep["mq0"][e] -= 1
    out = {"M_" + k: v for k, v in M.items()}
    for k, v in dep.items():
        d = np.cumsum(v)[:n]; out["D_" + k] = np.add.reduceat(d, np.arange(0, n, 1000)).astype(np.float64) / np.minimum(1000, n - np.arange(0, n, 1000))
    # allele counts at D-specific sites and at the sample's own het sites
    sites = json.load(open(X + "results/D_specific_sites_hg38.json")); het = json.load(open(X + "results/het_sites_20.json")).get(s, [])
    def count(pos, a1, a2):
        c = collections.Counter(); cq0 = collections.Counter()
        for col in bam.pileup(CHR, pos - 1, pos, truncate=True, stepper="nofilter", min_base_quality=20, max_depth=100000, ignore_overlaps=False, ignore_orphans=False):
            for pr in col.pileups:
                if pr.is_del or pr.is_refskip or pr.query_position is None: continue
                a = pr.alignment
                if a.is_unmapped or a.is_secondary or a.is_supplementary or a.is_duplicate: continue
                base = a.query_sequence[pr.query_position]
                if a.mapping_quality >= 20: c[base] += 1
                cq0[base] += 1
        return dict(a1=c.get(a1, 0), a2=c.get(a2, 0), tot=sum(c.values()), a1_all=cq0.get(a1, 0), a2_all=cq0.get(a2, 0), tot_all=sum(cq0.values()))
    out_ab = {"D_sites": [dict(pos=x["pos"], **count(x["pos"], x["Dallele"], x["other"])) for x in sites], "het_sites": [dict(pos=x[0], **count(x[0], x[1], x[2])) for x in het]}
    bam.close(); np.savez_compressed(X + "results/per_sample/%s.npz" % s, **out); json.dump(out_ab, open(X + "results/per_sample/%s_ab.json" % s, "w"))
    return True
if __name__ == "__main__":
    os.makedirs(X + "results/per_sample", exist_ok=True)
    plan = pd.read_csv(X + "results/stageW_30x_sample_plan.tsv", sep="\t"); rf = ref(); names = sys.argv[1:] or list(plan["sample"])
    for s in names:
        row = plan[plan["sample"] == s].iloc[0].to_dict(); t = time.time()
        if os.path.exists(X + "results/per_sample/%s.npz" % s): print(s, "done"); continue
        try:
            info = build_sparse(row); ok = metrics(row, rf); print(s, row["group"], info, "ok", ok, "%.0fs" % (time.time() - t), "used %.2f MB" % (L.used() / 1e6), flush=True)
        except Exception as e:
            print(s, "ERROR", repr(e)[:400], flush=True); raise
