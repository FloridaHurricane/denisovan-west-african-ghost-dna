# Stage Z4: (1) fill missing ancestral bases at chr2_213525 / chr2_139957 / chr20_6371 via LASTZ_NET (chimp+gorilla);
# (2) stream full Altai Denisovan snpAD VCF over each locus tract to get EXACT callable bp + private Altai Denisovan mutations!
# Strict 24 MB hard cap across all Stage Z4 downloads.
import os, sys, json, time, urllib.request, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl

Z4 = "/workspace/ghost-dna/followup/stageZ4/"
LOG = Z4 + "bytes_Z4.log"
CAP = 24_000_000
os.makedirs(Z4 + "scratch/idx", exist_ok=True)
os.makedirs(Z4 + "den_full", exist_ok=True)

# redirect Yl/L logging and scratch to stageZ4 with strict cap
L = Yl.L; Yl.Y = Z4; Yl.SC = Z4 + "scratch/"; L.LOG = LOG; L.LIMIT = CAP
_orig_http = L.http
def guarded_http(url, a=None, b=None, tag="x"):
    n = (b - a + 1) if (a is not None and b is not None) else 0
    if n > 3_500_000: raise RuntimeError(f"Single request {tag} {n} > 3.5 MB")
    if L.used() + n > CAP: raise RuntimeError(f"Stage cap: {L.used()} + {n} > {CAP}")
    return _orig_http(url, a, b, tag) if (a is not None or b is not None) else _orig_http(url, tag=tag)
L.http = guarded_http

def log_bytes(n, tag, src="ensembl"):
    with open(LOG, "a") as f: f.write(f"{n}\t{tag}\t{src}\n")

def fetch_lastz(ch, b, e, target_sp, tag):
    if L.used() > CAP: raise RuntimeError("Cap exceeded")
    url = f"https://rest.ensembl.org/alignment/region/human/{ch}:{b}-{e}?method=LASTZ_NET;species_set=homo_sapiens;species_set={target_sp}"
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "GhostDNA-research/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
    log_bytes(len(raw), tag)
    return json.loads(raw)

def fill_missing_anc(nm, ch, b, e):
    fn = Z4 + f"ancestral/{nm}.npz"
    z = dict(np.load(fn))
    if (z["conf"] >= 2).mean() > 0.85: return
    Llen = e - b + 1
    valid = {ord(x) for x in "ACGT"}
    for sp, key in (("pan_troglodytes", "c"), ("gorilla_gorilla", "g")):
        arr = z[key].copy()
        cur = b
        while cur <= e:
            ce = min(e, cur + 19999)
            if (arr[cur-b:ce-b+1] > 0).mean() > 0.90:
                cur = ce + 1; continue
            try:
                blks = fetch_lastz(ch, cur, ce, sp, f"lastz_{nm}_{sp[:3]}_{cur}")
            except Exception as ex:
                print(f"  WARN lastz {nm} {sp} {cur}: {ex}"); cur = ce + 1; continue
            for blk in blks:
                alns = {a["species"]: a for a in blk.get("alignments", [])}
                if "homo_sapiens" not in alns or sp not in alns: continue
                hs = alns["homo_sapiens"]; hseq = hs["seq"].upper(); sseq = alns[sp]["seq"].upper()
                if hs.get("strand", 1) != 1: continue
                pos = hs["start"]
                for i, hb in enumerate(hseq):
                    if hb == "-": continue
                    if b <= pos <= e and i < len(sseq) and ord(sseq[i]) in valid:
                        if arr[pos - b] == 0: arr[pos - b] = ord(sseq[i])
                    pos += 1
            cur = ce + 1; time.sleep(0.2)
        z[key] = arr
    # recompute anc & conf
    c_arr, g_arr, o_arr = z["c"], z["g"], z["o"]
    anc = np.zeros(Llen, dtype=np.uint8); conf = np.zeros(Llen, dtype=np.uint8)
    for i in range(Llen):
        c, g, o = int(c_arr[i]), int(g_arr[i]), int(o_arr[i])
        if c and c == g and c == o: anc[i] = c; conf[i] = 3
        elif c and (c == g or c == o): anc[i] = c; conf[i] = 2
        elif g and g == o: anc[i] = g; conf[i] = 2
        elif c and g == 0 and o == 0: anc[i] = c; conf[i] = 1
    z["anc"] = anc; z["conf"] = conf
    np.savez_compressed(fn, **z)
    print(f"filled {nm}: anc(>=2apes)={(conf>=2).mean()*100:.1f}% used={L.used()/1e6:.2f} MB", flush=True)

targets = json.load(open(Z4 + "results/targets.json"))
for t in targets:
    if t["name"] in ("chr2_213525", "chr2_139957", "chr20_6371"):
        fill_missing_anc(t["name"], t["ch"], t["b38"], t["e38"])

# Now estimate Altai Denisovan full VCF range-read size for each target
est_list = []
for t in targets:
    nm = t["name"]; ch = t["ch"]; s19 = t["s19"]; e19 = t["e19"]
    tb = Yl.tbi("den", ch)
    eb = L.est_bytes(tb, ch, s19, e19)
    est_list.append((nm, ch, s19, e19, eb))
    print(f"est den {nm:14s} hg19 {ch}:{s19}-{e19} ({(e19-s19)/1e3:.1f}kb) -> {eb/1e6:.2f} MB", flush=True)
tot_est = sum(x[4] for x in est_list)
print(f"TOTAL est den = {tot_est/1e6:.2f} MB, used so far = {L.used()/1e6:.2f} MB, projected = {(L.used()+tot_est)/1e6:.2f} MB", flush=True)

# Stream full Altai Denisovan VCF for chr10_D first, then all others while under 23.5 MB
for nm, ch, s19, e19, eb in est_list:
    out = Z4 + f"den_full/{nm}.npz"
    if os.path.exists(out): print(nm, "den_full exists"); continue
    if L.used() + eb > 23_500_000:
        print(f"SKIP {nm}: would exceed 23.5 MB ({(L.used()+eb)/1e6:.2f} MB)"); continue
    L19 = e19 - s19 + 1
    # store per-bp arrays over [s19, e19]:
    # gt: -1=missing/uncallable, 0=homREF, 1=hetALT, 2=homALT
    # alt_base: ASCII of ALT base when gt>0 (0 otherwise), ref_base: ASCII of REF
    # gq: int16 (-1 missing)
    gt_arr = np.full(L19, -1, dtype=np.int8)
    ref_arr = np.zeros(L19, dtype=np.uint8)
    alt_arr = np.zeros(L19, dtype=np.uint8)
    gq_arr = np.full(L19, -1, dtype=np.int16)
    valid = {ord(x) for x in "ACGT"}
    n_tot = 0; n_alt = 0
    for p, f in Yl.stream(Yl.ARCH["den"], Yl.tbi("den", ch), ch, s19, e19, f"denfull_{nm}"):
        if p < s19 or p > e19: continue
        ref = f[3].decode().upper()
        if len(ref) != 1 or ord(ref) not in valid: continue
        d = dict(zip(f[8].split(b":"), f[9].split(b":")))
        gt = d.get(b"GT", b".").decode()
        if "." in gt: continue
        als = [ref] + [x.upper() for x in f[4].decode().split(",") if x != "."]
        try:
            a1, a2 = [als[int(x)] for x in gt.replace("|", "/").split("/")]
        except Exception:
            continue
        if len(a1) != 1 or len(a2) != 1 or ord(a1) not in valid or ord(a2) not in valid: continue
        idx = p - s19
        ref_arr[idx] = ord(ref)
        if a1 == ref and a2 == ref:
            gt_arr[idx] = 0
        else:
            # pick the non-ref allele (if biallelic with ref, or both same non-ref)
            nonrefs = [x for x in (a1, a2) if x != ref]
            if len(set(nonrefs)) > 1: continue  # multiallelic het, skip
            alt_arr[idx] = ord(nonrefs[0])
            gt_arr[idx] = len(nonrefs)  # 1=het, 2=homALT
            n_alt += 1
        try: gq_arr[idx] = int(round(float(d.get(b"GQ", b"-1"))))
        except Exception: pass
        n_tot += 1
    np.savez_compressed(out, s19=s19, e19=e19, gt=gt_arr, ref=ref_arr, alt=alt_arr, gq=gq_arr)
    gq30 = ((gt_arr >= 0) & (gq_arr >= 30)).sum()
    print(f"OK den_full {nm:14s}: callable={n_tot}/{L19} (GQ>=30: {gq30}, {100*gq30/L19:.1f}%), alt_sites={n_alt}, used={L.used()/1e6:.2f} MB", flush=True)
