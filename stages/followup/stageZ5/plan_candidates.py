import sys, os, time, gzip, json, threading, urllib.request, numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed

sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L

Z5 = "/workspace/ghost-dna/followup/stageZ5/"
os.makedirs(Z5 + "scratch/idx", exist_ok=True)
os.makedirs(Z5 + "results", exist_ok=True)
LOG = Z5 + "bytes_Z5.log"
L.LOG = LOG
L.LIMIT = 4_700_000_000 # strict 4.7 GB hard cap (under 5.0 GB!)

G1K_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
DEN_URL = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
CHROMS = [str(i) for i in range(1, 23)]
BASE2CODE = {b"A": 1, b"C": 2, b"G": 3, b"T": 4}
LOCK = threading.Lock()

# 1) Load 1000G panel
panel = {}
for line in open(Z5 + "scratch/1kg_panel.txt"):
    if line.startswith("sample"): continue
    f = line.strip().split("\t")
    panel[f[0]] = f[2]

# 2) Build exact stratified candidate plan from sites_2kb.npz
z = np.load(Z5 + "results/sites_2kb.npz")
rng = np.random.default_rng(20261217)

def extract_merged_loci(lo, hi, exclude_mask_by_ch=None):
    loci = []
    for ch in CHROMS:
        arr = z["chr" + ch].astype(np.int32)
        cs = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(arr, axis=0)])
        w = cs[17:] - cs[:-17] # 34-kb windows at 2-kb step
        v = w[:, 1] # afr10_ooa0
        nsnv = w[:, 0]
        mask = (v >= lo) & (v <= hi) & (nsnv >= 200)
        if exclude_mask_by_ch is not None:
            mask &= ~exclude_mask_by_ch[ch]
        idx = np.where(mask)[0]
        if len(idx) == 0: continue
        splits = np.where(np.diff(idx) > 17)[0]
        groups = np.split(idx, splits + 1)
        for g in groups:
            # pick peak window in this merged locus
            best_i = int(g[np.argmax(v[g])])
            loci.append({
                "ch": ch,
                "pos0": best_i * 2000,
                "pos1": best_i * 2000 + 34000,
                "afr10_ooa0": int(v[best_i]),
                "afr08_ooa0": int(w[best_i, 2]),
                "afr08_ooa01": int(w[best_i, 3]),
                "n_snv": int(nsnv[best_i]),
                "locus_width_kb": int((g[-1] - g[0] + 17) * 2),
            })
    return loci

# Build exclusion masks hierarchically so strata are 100% disjoint!
excl = {ch: np.zeros(len(z["chr" + ch]) - 16, dtype=bool) for ch in CHROMS}

def mark_excl(loci):
    for l in loci:
        ch = l["ch"]
        i0 = max(0, l["pos0"] // 2000 - 17)
        i1 = min(len(excl[ch]), l["pos0"] // 2000 + 34)
        excl[ch][i0:i1] = True

s1_all = extract_merged_loci(40, 999999)
mark_excl(s1_all)
s2_all = extract_merged_loci(20, 39, excl)
mark_excl(s2_all)
s3_all = extract_merged_loci(10, 19, excl)
mark_excl(s3_all)

# Background non-overlapping 34-kb windows (step 17 bins = 34 kb, or 17-kb step to match Stage Z2)
s4_pool = []
for ch in CHROMS:
    arr = z["chr" + ch].astype(np.int32)
    cs = np.vstack([np.zeros((1, 7), np.int32), np.cumsum(arr, axis=0)])
    w = cs[17:] - cs[:-17]
    for i in range(0, len(w), 17):
        if not excl[ch][i] and w[i, 1] < 10 and w[i, 0] >= 200:
            s4_pool.append({
                "ch": ch, "pos0": i * 2000, "pos1": i * 2000 + 34000,
                "afr10_ooa0": int(w[i, 1]), "afr08_ooa0": int(w[i, 2]),
                "afr08_ooa01": int(w[i, 3]), "n_snv": int(w[i, 0]), "locus_width_kb": 34
            })

strata_totals = {
    "S1_ge40": len(s1_all),
    "S2_20_39": len(s2_all),
    "S3_10_19": len(s3_all),
    "S4_lt10_34kb_tiles": len(s4_pool),
}
print("Strata genome-wide totals:", strata_totals, flush=True)

# Sample S2, S3, S4
s2_samp = [s2_all[i] for i in rng.choice(len(s2_all), size=min(200, len(s2_all)), replace=False)]
s3_samp = [s3_all[i] for i in rng.choice(len(s3_all), size=min(100, len(s3_all)), replace=False)]
s4_samp = [s4_pool[i] for i in rng.choice(len(s4_pool), size=min(100, len(s4_pool)), replace=False)]

plan = []
for sname, items in [("S1_ge40", s1_all), ("S2_20_39", s2_samp), ("S3_10_19", s3_samp), ("S4_lt10", s4_samp)]:
    for it in items:
        it = dict(it)
        it["stratum"] = sname
        it["id"] = f"{sname}_chr{it['ch']}_{it['pos0']}"
        plan.append(it)

# Add Stage Z4 positive controls
targets = json.load(open("/workspace/ghost-dna/followup/stageZ4/results/targets.json"))
for t in targets:
    if t["kind"] == "African-only":
        plan.append({
            "id": f"CTRL_{t['name']}",
            "stratum": "CTRL",
            "ch": t["ch"],
            "pos0": t["s19"],
            "pos1": t["s19"] + 34000,
            "afr10_ooa0": -1, "afr08_ooa0": -1, "afr08_ooa01": -1, "n_snv": -1, "locus_width_kb": 34
        })

json.dump({"strata_totals": strata_totals, "n_plan": len(plan), "plan": plan},
          open(Z5 + "results/candidates_plan.json", "w"), indent=1)
print(f"Total planned windows: {len(plan)}", flush=True)

# 3) Download all 44 .tbi indexes (1000G + Den for chr1..22)
def get_tbi(kind, ch):
    fn = Z5 + f"scratch/idx/{kind}_chr{ch}.tbi"
    if not os.path.exists(fn):
        url = (G1K_URL if kind == "1kg" else DEN_URL) % ch + ".tbi"
        raw = L.http(url, tag=f"tbi_{kind}_{ch}")
        open(fn, "wb").write(gzip.decompress(raw))
    return L.parse_tbi(open(fn, "rb").read())

tbi_1kg = {}
tbi_den = {}
for ch in CHROMS:
    tbi_1kg[ch] = get_tbi("1kg", ch)
    tbi_den[ch] = get_tbi("den", ch)

# Also fetch 1000G header once (from chr22) to get exact AFR & OOA column indices
hdr_buf = L.http(G1K_URL % "22", 0, 120000, tag="1kg_hdr")
hdr_txt = b"".join(dd for _, _, dd in L.bgzf_iter2(hdr_buf)).decode("utf-8", "ignore")
afr_cols = []; ooa_cols = []
for line in hdr_txt.split("\n"):
    if line.startswith("#CHROM"):
        hdr = line.strip().split("\t")[9:]
        for idx, sm in enumerate(hdr):
            sp = panel.get(sm, "")
            if sp == "AFR": afr_cols.append(idx)
            elif sp in ("EUR", "EAS", "SAS"): ooa_cols.append(idx)
        break
afr_cols = np.array(afr_cols, dtype=np.int32)
ooa_cols = np.array(ooa_cols, dtype=np.int32)
print(f"Loaded 44 .tbi indexes + header ({len(afr_cols)} AFR, {len(ooa_cols)} OOA). Bytes used: {L.used()/1e6:.1f} MB", flush=True)

# Estimate total bytes for plan!
est_1k = sum(L.est_bytes(tbi_1kg[x["ch"]], x["ch"], x["pos0"], x["pos1"]) for x in plan)
est_dn = sum(L.est_bytes(tbi_den[x["ch"]], x["ch"], x["pos0"], x["pos1"]) for x in plan)
print(f"Estimated bytes for {len(plan)} windows: 1000G={est_1k/1e6:.1f} MB, Den={est_dn/1e6:.1f} MB, Sum={(est_1k+est_dn)/1e6:.1f} MB", flush=True)
print(f"Projected total bytes = {(L.used() + est_1k + est_dn)/1e6:.1f} MB (hard cap = 4700 MB)", flush=True)
