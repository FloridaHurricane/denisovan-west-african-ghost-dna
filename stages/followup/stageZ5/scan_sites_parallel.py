import sys, os, time, subprocess, numpy as np
from concurrent.futures import ProcessPoolExecutor, as_completed

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
os.makedirs(Z5 + "results", exist_ok=True)
os.makedirs(Z5 + "scratch/ch", exist_ok=True)
LOG = Z5 + "bytes_Z5.log"
URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"

CHROMS = [str(i) for i in range(1, 23)]
CH_LEN = {
    "1": 249250621, "2": 243199373, "3": 198022430, "4": 191154276,
    "5": 180915260, "6": 171115067, "7": 159138663, "8": 146364022,
    "9": 141213431, "10": 135534747, "11": 135006516, "12": 133851895,
    "13": 115169878, "14": 107349540, "15": 102531392, "16": 90354753,
    "17": 81195210, "18": 78077248, "19": 59128983, "20": 63025520,
    "21": 48129895, "22": 51304566,
}
BIN = 2000
VALID = {b"A", b"C", b"G", b"T"}

def parse_af(info, key):
    idx = info.find(key)
    if idx < 0: return -1.0
    s = idx + len(key)
    e = info.find(b";", s)
    val = info[s:e] if e >= 0 else info[s:]
    if b"," in val: return -1.0
    return float(val)

def process_chrom(args):
    ch, a, b = args
    out_fn = Z5 + f"scratch/ch/chr{ch}.npy"
    if os.path.exists(out_fn):
        return ch, 0, 0, 0.0
    t0 = time.time()
    arr = np.zeros((CH_LEN[ch] // BIN + 2, 7), dtype=np.uint16)
    ch_b = ch.encode("ascii")
    # fetch exact range [a, b+70000]
    end_byte = b + 70000
    cmd = f"curl -sL --retry 5 --retry-delay 3 -r {a}-{end_byte} '{URL}' | gzip -dc 2>/dev/null"
    proc = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE, bufsize=1<<20)
    n_snv = 0
    seen_ch = False
    for line in proc.stdout:
        if not line or line[0] == 35: continue
        t1 = line.find(b"\t")
        if t1 < 0: continue
        lc = line[:t1]
        if lc != ch_b:
            if seen_ch: break
            continue
        seen_ch = True
        t2 = line.find(b"\t", t1 + 1)
        t3 = line.find(b"\t", t2 + 1)
        t4 = line.find(b"\t", t3 + 1)
        t5 = line.find(b"\t", t4 + 1)
        if t4 - t3 != 2 or t5 - t4 != 2: continue
        if line[t3+1:t4] not in VALID or line[t4+1:t5] not in VALID: continue
        pos = int(line[t1+1:t2])
        bi = pos // BIN
        arr[bi, 0] += 1
        n_snv += 1
        t6 = line.find(b"\t", t5 + 1)
        t7 = line.find(b"\t", t6 + 1)
        info = line[t7+1:]
        afr = parse_af(info, b"AFR_AF=")
        if afr < 0: continue
        eur = parse_af(info, b"EUR_AF=")
        eas = parse_af(info, b"EAS_AF=")
        sas = parse_af(info, b"SAS_AF=")
        if eur < 0 or eas < 0 or sas < 0: continue
        if afr >= 0.08:
            ooa_mean = (eur + eas + sas) / 3.0
            if ooa_mean <= 0.15:
                if eur == 0.0 and eas == 0.0 and sas == 0.0:
                    arr[bi, 2] += 1
                    if afr >= 0.10: arr[bi, 1] += 1
                if ooa_mean <= 0.01: arr[bi, 3] += 1
                if ooa_mean <= 0.03: arr[bi, 4] += 1
                if afr >= 0.10 and ooa_mean <= 0.05: arr[bi, 5] += 1
                if afr - ooa_mean >= 0.15: arr[bi, 6] += 1
        rafr = 1.0 - afr
        if rafr >= 0.08:
            reur = 1.0 - eur; reas = 1.0 - eas; rsas = 1.0 - sas
            rooa_mean = (reur + reas + rsas) / 3.0
            if rooa_mean <= 0.15:
                if reur == 0.0 and reas == 0.0 and rsas == 0.0:
                    arr[bi, 2] += 1
                    if rafr >= 0.10: arr[bi, 1] += 1
                if rooa_mean <= 0.01: arr[bi, 3] += 1
                if rooa_mean <= 0.03: arr[bi, 4] += 1
                if rafr >= 0.10 and rooa_mean <= 0.05: arr[bi, 5] += 1
                if rafr - rooa_mean >= 0.15: arr[bi, 6] += 1
    proc.terminate()
    proc.wait()
    if n_snv < 500_000:
        raise RuntimeError(f"chr{ch} too few SNVs ({n_snv}), likely truncated")
    np.save(out_fn, arr)
    return ch, end_byte - a + 1, n_snv, time.time() - t0

if __name__ == "__main__":
    # Log the ~521 MB from the earlier aborted chr1-5 stream for honest accounting
    log_txt = open(LOG).read() if os.path.exists(LOG) else ""
    if "aborted_sites_stream_chr1_5" not in log_txt:
        with open(LOG, "a") as f:
            f.write("521019762\taborted_sites_stream_chr1_5\tstream\n")

    tbi = L.parse_tbi(open(Z5 + "scratch/1kg_sites.tbi", "rb").read())
    chs = CHROMS + ["X"]
    starts = {c: min(x >> 16 for x in tbi[c][1] if x > 0) for c in chs}
    jobs = [(c, starts[c], starts[chs[i+1]] - 1) for i, c in enumerate(CHROMS)]
    t_all = time.time()
    tot_snv = 0
    tot_bytes = 0
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(process_chrom, j): j[0] for j in jobs}
        for fut in as_completed(futs):
            ch, nb, nsnv, dt = fut.result()
            tot_snv += nsnv
            tot_bytes += nb
            if nb > 0:
                with open(LOG, "a") as f:
                    f.write(f"{nb}\t1kg_v5c_sites_chr{ch}\tstream\n")
            print(f"chr{ch:>2}: {nsnv:9,d} SNVs  ({nb/1e6:5.1f} MB, {dt:5.1f}s)", flush=True)
    # merge into single npz and remove per-chr npy
    merged = {f"chr{c}": np.load(Z5 + f"scratch/ch/chr{c}.npy") for c in CHROMS}
    np.savez_compressed(Z5 + "results/sites_2kb.npz", **merged)
    for c in CHROMS:
        os.remove(Z5 + f"scratch/ch/chr{c}.npy")
    print(f"ALL 22 AUTOSOMES DONE in {time.time()-t_all:.1f}s! {tot_snv:,} SNVs, {tot_bytes/1e6:.1f} MB this run.", flush=True)
