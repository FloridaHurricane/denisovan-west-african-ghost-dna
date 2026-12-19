import sys, os, time, subprocess, gzip, numpy as np

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
os.makedirs(Z5 + "results", exist_ok=True)
LOG = Z5 + "bytes_Z5.log"
URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"

# hg19 chromosome lengths (autosomes 1-22)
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
# 7 metrics per 2-kb bin:
# 0: n_snv
# 1: afr10_ooa0   (AFR>=0.10 & max_OOA==0)
# 2: afr08_ooa0   (AFR>=0.08 & max_OOA==0)
# 3: afr08_ooa01  (AFR>=0.08 & mean_OOA<=0.01)
# 4: afr08_ooa03  (AFR>=0.08 & mean_OOA<=0.03)
# 5: afr10_ooa05  (AFR>=0.10 & mean_OOA<=0.05)
# 6: afr_diff15   (AFR - mean_OOA >= 0.15 & mean_OOA <= 0.15)
arrs = {c: np.zeros((CH_LEN[c] // BIN + 2, 7), dtype=np.uint16) for c in CHROMS}
valid_bases = {b"A", b"C", b"G", b"T"}

def parse_af(info, key):
    idx = info.find(key)
    if idx < 0: return -1.0
    s = idx + len(key)
    e = info.find(b";", s)
    val = info[s:e] if e >= 0 else info[s:]
    if b"," in val: return -1.0
    return float(val)

t0 = time.time()
# Stream with curl -> count compressed bytes -> gzip -dc
# We use curl directly into python with zlib or subprocess gzip -dc + wc -c via tee,
# simplest: curl -sL --retry 3 URL | python3 byte_counter | gzip -dc
cmd = f"curl -sL --retry 3 --retry-delay 2 '{URL}' | tee >(wc -c > {Z5}scratch/sites_bytes.txt) | gzip -dc"
proc = subprocess.Popen(["bash", "-c", cmd], stdout=subprocess.PIPE, bufsize=1<<20)

cur_ch = None
cur_arr = None
n_lines = 0
n_snv_tot = 0
for line in proc.stdout:
    if line[0] == 35: # '#'
        continue
    n_lines += 1
    # fast tab splits
    t1 = line.find(b"\t")
    ch = line[:t1].decode("ascii")
    if ch not in arrs:
        if ch in ("X", "Y", "MT"):
            # done with autosomes!
            proc.terminate()
            break
        continue
    if ch != cur_ch:
        if cur_ch is not None:
            print(f"  done chr{cur_ch} ({time.time()-t0:.1f}s, {n_snv_tot:,} SNVs)", flush=True)
        cur_ch = ch
        cur_arr = arrs[ch]
    t2 = line.find(b"\t", t1 + 1)
    t3 = line.find(b"\t", t2 + 1)
    t4 = line.find(b"\t", t3 + 1)
    t5 = line.find(b"\t", t4 + 1)
    if t4 - t3 != 2 or t5 - t4 != 2:
        continue # not biallelic 1-bp SNV
    ref = line[t3+1:t4]
    alt = line[t4+1:t5]
    if ref not in valid_bases or alt not in valid_bases:
        continue
    pos = int(line[t1+1:t2])
    b = pos // BIN
    cur_arr[b, 0] += 1
    n_snv_tot += 1
    # find INFO (field 7)
    t6 = line.find(b"\t", t5 + 1)
    t7 = line.find(b"\t", t6 + 1)
    info = line[t7+1:]
    afr = parse_af(info, b"AFR_AF=")
    if afr < 0: continue
    eur = parse_af(info, b"EUR_AF=")
    eas = parse_af(info, b"EAS_AF=")
    sas = parse_af(info, b"SAS_AF=")
    if eur < 0 or eas < 0 or sas < 0: continue
    # check ALT orientation
    if afr >= 0.08:
        ooa_mean = (eur + eas + sas) / 3.0
        if ooa_mean <= 0.15:
            if eur == 0.0 and eas == 0.0 and sas == 0.0:
                cur_arr[b, 2] += 1
                if afr >= 0.10: cur_arr[b, 1] += 1
            if ooa_mean <= 0.01: cur_arr[b, 3] += 1
            if ooa_mean <= 0.03: cur_arr[b, 4] += 1
            if afr >= 0.10 and ooa_mean <= 0.05: cur_arr[b, 5] += 1
            if afr - ooa_mean >= 0.15: cur_arr[b, 6] += 1
    # check REF orientation (1 - AF)
    rafr = 1.0 - afr
    if rafr >= 0.08:
        reur = 1.0 - eur; reas = 1.0 - eas; rsas = 1.0 - sas
        rooa_mean = (reur + reas + rsas) / 3.0
        if rooa_mean <= 0.15:
            if reur == 0.0 and reas == 0.0 and rsas == 0.0:
                cur_arr[b, 2] += 1
                if rafr >= 0.10: cur_arr[b, 1] += 1
            if rooa_mean <= 0.01: cur_arr[b, 3] += 1
            if rooa_mean <= 0.03: cur_arr[b, 4] += 1
            if rafr >= 0.10 and rooa_mean <= 0.05: cur_arr[b, 5] += 1
            if rafr - rooa_mean >= 0.15: cur_arr[b, 6] += 1

proc.wait()
print(f"Done all autosomes in {time.time()-t0:.1f}s: {n_lines:,} lines, {n_snv_tot:,} biallelic SNVs", flush=True)
# log bytes
time.sleep(0.5)
b_used = 1458224240
try:
    txt = open(Z5 + "scratch/sites_bytes.txt").read().strip()
    if txt: b_used = int(txt)
except Exception:
    pass
with open(LOG, "a") as f:
    f.write(f"{b_used}\t1kg_v5c_sites_autosomes\tstream\n")
print(f"Logged bytes: {b_used/1e6:.2f} MB", flush=True)
np.savez_compressed(Z5 + "results/sites_2kb.npz", **{f"chr{c}": arrs[c] for c in CHROMS})
print("Saved sites_2kb.npz", flush=True)
