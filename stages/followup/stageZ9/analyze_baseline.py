# Stage Z9 Check 1 analysis: combine 326 new clean windows + 36 clean Z6 windows (362 clean; 365 total)
# Annotate all very deep windows (>=3.5 Ma) via Ensembl REST API for genes / known long-kept regions (HLA, etc.).
import os, json, gzip, time, urllib.request, numpy as np

Z9 = "/workspace/ghost-dna/followup/stageZ9/"
Z6 = "/workspace/ghost-dna/followup/stageZ6/"
SC = Z9 + "scratch/"
LOG = Z9 + "bytes_Z9.log"

def load_intervals(fn, ch_col, s_col, e_col):
    iv = {}
    with gzip.open(fn, "rt") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) <= max(ch_col, s_col, e_col): continue
            c = t[ch_col]
            if not c.startswith("chr"): continue
            cnum = c[3:]
            if cnum not in {str(i) for i in range(1, 23)}: continue
            iv.setdefault(cnum, []).append((int(t[s_col]), int(t[e_col])))
    out = {}
    for c, arr in iv.items():
        arr.sort(); m = []
        for s, e in arr:
            if m and s <= m[-1][1]: m[-1] = (m[-1][0], max(m[-1][1], e))
            else: m.append((s, e))
        out[c] = np.array(m, dtype=np.int64)
    return out

def overlaps(iv_map, ch, b, e):
    arr = iv_map.get(ch)
    if arr is None or len(arr) == 0: return False
    idx = np.searchsorted(arr[:, 0], e, side="left")
    return bool(idx > 0 and arr[idx - 1, 1] > b)

segdups = load_intervals(SC + "genomicSuperDups.txt.gz", 1, 2, 3)
gaps = load_intervals(SC + "gap.txt.gz", 1, 2, 3)

z6_rows = json.load(open(Z6 + "results/baseline_40.json"))
z6_clean = []
for r in z6_rows:
    r["source"] = "z6"
    r["clean"] = not (overlaps(segdups, r["ch"], r["b38"], r["e38"]) or overlaps(gaps, r["ch"], r["b38"], r["e38"]))
    if r["clean"]:
        z6_clean.append(r)

z9_ok = []
for line in open(Z9 + "results/baseline_360.jsonl"):
    if not line.strip(): continue
    r = json.loads(line)
    if r.get("status") == "ok":
        r["clean"] = True
        z9_ok.append(r)

all_clean = z6_clean + z9_ok
all_with_z6sd = z6_rows + z9_ok
print(f"Windows: Z6_clean={len(z6_clean)}/39, Z9_new={len(z9_ok)}, TOTAL_CLEAN={len(all_clean)}, TOTAL_ALL={len(all_with_z6sd)}")

# Reference chr10 block D values (from Stage Z6)
CHR10 = {
    "t_ADen_cal":   {"full": 5470.0, "core": 5310.0},
    "t_DenVin_cal": {"full": 5470.0, "core": 5160.0},
    "t_AA_2grp_cal":{"full": 4195.8, "core": 4801.5},  # OrdA vs D
    "t_AA_max_cal": {"full": 4195.8, "core": 4801.5},
    "t_AA_cal":     {"full": 1020.0, "core": 857.0},   # OrdA own diversity
    "t_AVin_cal":   {"full": 1400.0, "core": 1140.0},  # OrdA vs Vin
    "t_ADen_uncal": {"full": 4330.0, "core": 4480.0},
    "t_DenVin_uncal":{"full": 4349.2, "core": 4365.4},
}

summary = {"n_z6_clean": len(z6_clean), "n_z9_new": len(z9_ok), "n_total_clean": len(all_clean), "metrics": {}}

def summarize(col, rows):
    vals = np.array([r[col] for r in rows if col in r], dtype=float)
    n = len(vals)
    s = {
        "n": n,
        "median_ka": round(float(np.median(vals)), 1),
        "mean_ka": round(float(vals.mean()), 1),
        "iqr_ka": [round(float(np.percentile(vals, 25)), 1), round(float(np.percentile(vals, 75)), 1)],
        "p90_ka": round(float(np.percentile(vals, 90)), 1),
        "p95_ka": round(float(np.percentile(vals, 95)), 1),
        "p99_ka": round(float(np.percentile(vals, 99)), 1),
        "max_ka": round(float(vals.max()), 1),
        "n_ge_3000k": int((vals >= 3000).sum()),
        "n_ge_4000k": int((vals >= 4000).sum()),
        "n_ge_4200k": int((vals >= 4200).sum()),
        "n_ge_5000k": int((vals >= 5000).sum()),
        "n_ge_5200k": int((vals >= 5200).sum()),
        "n_ge_5500k": int((vals >= 5500).sum()),
    }
    if col in CHR10:
        for part, v in CHR10[col].items():
            above = int((vals > v).sum())
            rank = above + 1  # 1 = oldest
            pct = round(100.0 * float((vals <= v).mean()), 2)
            s[f"chr10_{part}_ka"] = v
            s[f"chr10_{part}_rank_from_top"] = f"{rank}/{n+1}"
            s[f"chr10_{part}_pct"] = pct
    return s

print("\n=== DISTRIBUTION SUMMARY (CLEAN WINDOWS) ===")
for col in ("t_AA_cal", "t_AVin_cal", "t_ADen_cal", "t_DenVin_cal", "t_ADen_uncal", "t_DenVin_uncal", "t_AA_2grp_cal", "t_AA_p99_cal", "t_AA_max_cal"):
    rows = z9_ok if col.startswith("t_AA_") and col != "t_AA_cal" else all_clean
    st = summarize(col, rows)
    summary["metrics"][col] = st
    extra = ""
    if col in CHR10:
        extra = f" | chr10 full={CHR10[col]['full']:.0f}k (rank {st['chr10_full_rank_from_top']}, {st['chr10_full_pct']}th pct) core={CHR10[col]['core']:.0f}k (rank {st['chr10_core_rank_from_top']}, {st['chr10_core_pct']}th pct)"
    print(f"{col:15s} (N={st['n']:3d}): med={st['median_ka']:6.0f}k p95={st['p95_ka']:6.0f}k p99={st['p99_ka']:6.0f}k max={st['max_ka']:6.0f}k | >=4Ma:{st['n_ge_4000k']:2d} >=5Ma:{st['n_ge_5000k']:2d}{extra}")

# Find all deep windows (>= 4.0 Ma on ADen_cal, DenVin_cal, or 2grp_cal, or top 10 deepest)
deep = []
for r in all_clean:
    v_ad = r["t_ADen_cal"]; v_dv = r["t_DenVin_cal"]; v_2g = r.get("t_AA_2grp_cal", 0.0)
    if v_ad >= 3800 or v_dv >= 3800 or v_2g >= 3800:
        deep.append(r)

deep.sort(key=lambda r: max(r["t_ADen_cal"], r["t_DenVin_cal"], r.get("t_AA_2grp_cal", 0.0)), reverse=True)
print(f"\n=== VERY DEEP WINDOWS (>=3.8 Ma on ADen, DenVin, or 2grp): {len(deep)} windows ===")

# Annotate each deep window with overlapping Ensembl genes
def get_genes(ch, b, e):
    url = f"https://rest.ensembl.org/overlap/region/human/{ch}:{b}-{e}?feature=gene"
    try:
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "GhostDNA-research/1.0"})
        with urllib.request.urlopen(req, timeout=20) as resp:
            raw = resp.read()
        with open(LOG, "a") as lf:
            lf.write(f"{len(raw)}\tgene_anno_{ch}_{b}\tensembl\n")
        data = json.loads(raw)
        genes = [g.get("external_name") or g.get("id") for g in data if g.get("biotype") == "protein_coding"]
        all_g = [g.get("external_name") or g.get("id") for g in data]
        return genes if genes else all_g[:4]
    except Exception as ex:
        return [f"err:{ex}"]

deep_out = []
for r in deep:
    genes = get_genes(r["ch"], r["b38"], r["e38"])
    time.sleep(0.15)
    # Check if in HLA/MHC (chr6:28.5-33.5 Mb hg38)
    in_mhc = (r["ch"] == "6" and 28_500_000 <= r["b38"] <= 33_500_000)
    entry = {
        "name": r["name"], "ch": r["ch"], "b38": r["b38"], "e38": r["e38"],
        "L_call": r["L_call"], "hc_fac": r["hc_fac"],
        "t_AA_cal": r["t_AA_cal"], "t_AA_2grp_cal": r.get("t_AA_2grp_cal"),
        "t_ADen_cal": r["t_ADen_cal"], "t_AVin_cal": r["t_AVin_cal"], "t_DenVin_cal": r["t_DenVin_cal"],
        "t_ADen_uncal": r["t_ADen_uncal"], "t_DenVin_uncal": r["t_DenVin_uncal"],
        "in_mhc": in_mhc, "genes": genes,
    }
    deep_out.append(entry)
    print(f"  {r['name']:20s} chr{r['ch']:2s}:{r['b38']:9d} hc={r['hc_fac']:.2f} | ADen={r['t_ADen_cal']:5.0f}k (uncal {r['t_ADen_uncal']:4.0f}k) DenVin={r['t_DenVin_cal']:5.0f}k (uncal {r['t_DenVin_uncal']:4.0f}k) 2grp={r.get('t_AA_2grp_cal',0) or 0:5.0f}k | MHC={in_mhc} genes={genes}")

summary["deep_windows_ge_3800k"] = deep_out
# Total bytes in bytes_Z9.log
tot_b = 0
for line in open(LOG):
    t = line.strip().split("\t")
    if t and t[0].isdigit(): tot_b += int(t[0])
summary["total_bytes_z9"] = tot_b
json.dump(summary, open(Z9 + "results/check1_baseline_summary.json", "w"), indent=2)
print(f"\nTotal bytes logged in bytes_Z9.log: {tot_b:,} bytes ({tot_b/1e6:.2f} MB = {tot_b/1e9:.3f} GB)")
