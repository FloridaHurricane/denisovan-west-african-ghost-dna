# Stage Z6 Part 1: Population B test at chr10 block D (hg19 chr10:66,424,408-66,458,668; hg38 chr10:64,664,651-64,698,911).
# UNTESTED HYPOTHESIS WORK. Open data only, free local Python (<= 2 threads).
import os, sys, json, numpy as np
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z6 = "/workspace/ghost-dna/followup/stageZ6/"
Z4 = "/workspace/ghost-dna/followup/stageZ4/"
SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
LOG = Z6 + "bytes_Z6.log"
CAP = 1_500_000_000  # 1.5 GB safety cap (well under 2 GB)
os.makedirs(Z6 + "scratch/idx", exist_ok=True)
os.makedirs(Z6 + "results", exist_ok=True)

L = Yl.L; Yl.Y = Z6; Yl.SC = Z6 + "scratch/"; L.LOG = LOG; L.LIMIT = CAP
Yl.ARCH["alt"] = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz"

s19, e19 = 66424408, 66458668
lo38, hi38 = 64664651, 64698911

def fetch_arch_full(tag, ch, s19, e19, out_fn):
    if os.path.exists(out_fn):
        return np.load(out_fn)
    L19 = e19 - s19 + 1
    gt_arr = np.full(L19, -1, dtype=np.int8)
    ref_arr = np.zeros(L19, dtype=np.uint8)
    alt_arr = np.zeros(L19, dtype=np.uint8)
    gq_arr = np.full(L19, -1, dtype=np.int16)
    valid = {ord(x) for x in "ACGT"}
    n_tot = 0; n_alt = 0
    for p, f in Yl.stream(Yl.ARCH[tag], Yl.tbi(tag, ch), ch, s19, e19, f"{tag}full_chr10D"):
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
            nonrefs = [x for x in (a1, a2) if x != ref]
            if len(set(nonrefs)) > 1: continue
            alt_arr[idx] = ord(nonrefs[0])
            gt_arr[idx] = len(nonrefs)
            n_alt += 1
        try: gq_arr[idx] = int(round(float(d.get(b"GQ", b"-1"))))
        except Exception: pass
        n_tot += 1
    np.savez_compressed(out_fn, s19=s19, e19=e19, gt=gt_arr, ref=ref_arr, alt=alt_arr, gq=gq_arr)
    gq30 = int(((gt_arr >= 0) & (gq_arr >= 30)).sum())
    print(f"Fetched {tag}: callable={n_tot}/{L19} (GQ>=30: {gq30}, {100*gq30/L19:.1f}%), alt_sites={n_alt}, bytes={L.used()/1e6:.2f} MB", flush=True)
    return np.load(out_fn)

vin = fetch_arch_full("vin", "10", s19, e19, Z6 + "results/vin_full_chr10D.npz")
alt = fetch_arch_full("alt", "10", s19, e19, Z6 + "results/alt_full_chr10D.npz")
den = np.load(Z4 + "den_full/chr10_D.npz")
anc = np.load(Z4 + "ancestral/chr10_D.npz")
z = np.load(SL + "chr10_D.npz")
hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)

sc = hs["score"][Dt.hid]
H_hid = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])][:, Dt.hid]
mem_afr = np.where((sc >= 0.75) & Dt.AFRICANS)[0]
nonm_afr = np.where((sc < 0.25) & Dt.AFRICANS)[0]
nonm_ooa = np.where((sc < 0.25) & Dt.G["OutOfAfrica"])[0]
print(f"Counts: D_AFR={len(mem_afr)}, Ord_AFR={len(nonm_afr)}, Ord_OOA={len(nonm_ooa)}")

MU_MAIN = 0.5e-9
MU_LOW = 1.25e-8 / 29.0
# Fossil ages (ka): Altai Denisovan ~65 ka, Vindija 33.19 ~52 ka, Altai Neanderthal ~122 ka (Pruefer et al. 2014/2017)
FOSSIL = {"D": 0.0, "OrdA": 0.0, "OrdO": 0.0, "Den": 65.0, "Vin": 52.0, "Alt": 122.0}

anc_b38 = int(anc["b38"])
poly_map = {}
for k, p in enumerate(z["pos"]):
    if lo38 <= p <= hi38:
        poly_map[int(p) - lo38] = (k, ord(str(z["ref"][k]).upper()), ord(str(z["alt"][k]).upper()))

def analyze_region(label, off_lo, off_hi, require_all_arch=True):
    # Local human-chimp divergence calibration (same as Stage Z4 plot_Z4.py)
    i_a = np.arange((lo38 + off_lo) - anc_b38, (lo38 + off_hi) - anc_b38 + 1)
    ok_hc = (anc["h"][i_a] > 0) & (anc["c"][i_a] > 0)
    d_hc = float((anc["h"][i_a][ok_hc] != anc["c"][i_a][ok_hc]).mean())
    hc_fac = d_hc / 0.0123

    # Build allele frequency / dosage arrays over callable sites
    L_call = 0
    rows = []  # (off, pD, pOrdA, pOrdO, gDen, gVin, gAlt, in_gnomad, k_or_neg1, flip)
    skipped_tri = 0
    for off in range(off_lo, off_hi + 1):
        ia = (lo38 + off) - anc_b38
        if off >= len(den["gt"]) or ia >= len(anc["anc"]): continue
        if anc["conf"][ia] < 2: continue
        hr = int(anc["h"][ia]); dr = int(den["ref"][off])
        if hr == 0 or dr == 0 or hr != dr: continue
        if den["gt"][off] < 0 or den["gq"][off] < 30: continue
        if require_all_arch:
            if vin["gt"][off] < 0 or vin["gq"][off] < 30: continue
            if alt["gt"][off] < 0 or alt["gq"][off] < 30: continue
            if int(vin["ref"][off]) != dr or int(alt["ref"][off]) != dr: continue
        ab = int(anc["anc"][ia])
        # Collect all alleles observed at this site
        has_g = off in poly_map
        alt_set = set()
        if has_g:
            k, gr, ga = poly_map[off]
            if gr != dr: continue
            alt_set.add(ga)
        if den["gt"][off] > 0: alt_set.add(int(den["alt"][off]))
        if require_all_arch:
            if vin["gt"][off] > 0: alt_set.add(int(vin["alt"][off]))
            if alt["gt"][off] > 0: alt_set.add(int(alt["alt"][off]))
        if len(alt_set) > 1:
            skipped_tri += 1; continue
        L_call += 1
        if len(alt_set) == 0:
            continue  # invariant across all modern + archaic
        alt_b = next(iter(alt_set))
        if ab != dr and ab != alt_b:
            skipped_tri += 1; L_call -= 1; continue
        flip = (ab == alt_b)
        if has_g:
            k, gr, ga = poly_map[off]
            pD = float(H_hid[k, mem_afr].mean())
            pA = float(H_hid[k, nonm_afr].mean())
            pO = float(H_hid[k, nonm_ooa].mean())
            if flip:
                pD, pA, pO = 1.0 - pD, 1.0 - pA, 1.0 - pO
        else:
            pD = pA = pO = 1.0 if flip else 0.0
        gDen = float(den["gt"][off]) / 2.0
        gVin = float(vin["gt"][off]) / 2.0 if require_all_arch else np.nan
        gAlt = float(alt["gt"][off]) / 2.0 if require_all_arch else np.nan
        if flip:
            gDen = 1.0 - gDen
            if require_all_arch:
                gVin = 1.0 - gVin; gAlt = 1.0 - gAlt
        rows.append((off, pD, pA, pO, gDen, gVin, gAlt, has_g, k if has_g else -1, flip))

    arr = np.array([(r[1], r[2], r[3], r[4], r[5], r[6]) for r in rows], dtype=np.float64)
    pD, pA, pO, gDen, gVin, gAlt = arr.T

    # Pairwise expected differences (out of L_call)
    def diff_p(u, v): return float(np.sum(u * (1.0 - v) + (1.0 - u) * v))
    nD, nA, nO = len(mem_afr), len(nonm_afr), len(nonm_ooa)
    diffs = {
        "D_D": float(np.sum(2.0 * pD * (1.0 - pD) * (nD / (nD - 1)))),
        "OrdA_OrdA": float(np.sum(2.0 * pA * (1.0 - pA) * (nA / (nA - 1)))),
        "OrdO_OrdO": float(np.sum(2.0 * pO * (1.0 - pO) * (nO / (nO - 1)))),
        "OrdA_D": diff_p(pA, pD),
        "OrdO_D": diff_p(pO, pD),
        "OrdA_OrdO": diff_p(pA, pO),
        "D_Den": diff_p(pD, gDen),
        "OrdA_Den": diff_p(pA, gDen),
        "OrdO_Den": diff_p(pO, gDen),
    }
    if require_all_arch:
        diffs.update({
            "D_Vin": diff_p(pD, gVin),
            "OrdA_Vin": diff_p(pA, gVin),
            "OrdO_Vin": diff_p(pO, gVin),
            "D_Alt": diff_p(pD, gAlt),
            "OrdA_Alt": diff_p(pA, gAlt),
            "OrdO_Alt": diff_p(pO, gAlt),
            "Den_Vin": diff_p(gDen, gVin),
            "Den_Alt": diff_p(gDen, gAlt),
            "Vin_Alt": diff_p(gVin, gAlt),
        })

    # Clock ages: T = (d / (2 * mu) + (t1 + t2) / 2) / 1e3 (in ka)
    # Calibrated: divide d by hc_fac (i.e. local mu = MU_MAIN * hc_fac)
    def t_ka(key, mu=MU_MAIN, cal=False):
        a1, a2 = key.split("_")
        d = diffs[key] / L_call
        if cal: d = d / hc_fac
        return (d / (2.0 * mu) + 0.5 * (FOSSIL[a1] + FOSSIL[a2]) * 1e3) / 1e3

    ages_uncal = {k: round(t_ka(k, MU_MAIN, False), 1) for k in diffs}
    ages_cal = {k: round(t_ka(k, MU_MAIN, True), 1) for k in diffs}
    ages_lowmu_cal = {k: round(t_ka(k, MU_LOW, True), 1) for k in diffs}
    per10kb = {k: round(1e4 * diffs[k] / L_call, 2) for k in diffs}

    # Distribution of pairwise distances WITHIN Ord_AFR (sample 300 haplotypes deterministically)
    g_rows = [r for r in rows if r[7]]
    rng = np.random.default_rng(42)
    sub_ord = rng.choice(nonm_afr, min(300, len(nonm_afr)), replace=False)
    G_ord = np.array([H_hid[r[8], sub_ord] for r in g_rows], dtype=np.float32)
    for j, r in enumerate(g_rows):
        if r[9]: G_ord[j] = 1.0 - G_ord[j]
    # Pairwise Manhattan distances among sub_ord
    pw = np.abs(G_ord[:, :, None] - G_ord[:, None, :]).sum(0)
    triu = pw[np.triu_indices(len(sub_ord), k=1)]
    ord_pw_stats = {
        "mean_diffs": round(float(triu.mean()), 2),
        "median_diffs": round(float(np.median(triu)), 2),
        "p90_diffs": round(float(np.percentile(triu, 90)), 2),
        "p95_diffs": round(float(np.percentile(triu, 95)), 2),
        "max_diffs": round(float(triu.max()), 2),
        "p95_ka_uncal": round(float(np.percentile(triu, 95) / L_call / (2 * MU_MAIN) / 1e3), 1),
        "p95_ka_cal": round(float(np.percentile(triu, 95) / L_call / hc_fac / (2 * MU_MAIN) / 1e3), 1),
        "max_ka_cal": round(float(triu.max() / L_call / hc_fac / (2 * MU_MAIN) / 1e3), 1),
    }

    # Derived-mutation pattern (crucial Pop A vs Pop B test!)
    # Check both fixed/near-fixed (>=0.80 vs <0.05) and relaxed (>=0.50 vs <0.10)
    der = {
        # Shared by (D + Den) absent in Ord_AFR
        "sh_D_Den_not_Ord": int(((pD >= 0.80) & (gDen >= 0.5) & (pA < 0.05)).sum()),
        # Shared by (Ord_AFR + Den) absent in D
        "sh_Ord_Den_not_D": int(((pA >= 0.80) & (gDen >= 0.5) & (pD < 0.05)).sum()),
        # Fixed/near-fixed in Ord_AFR (>=0.80) and ABSENT in both D (<0.05) and Den (==0) -> Pop B stem candidate!
        "priv_Ord_not_D_not_Den": int(((pA >= 0.80) & (pD < 0.05) & (gDen == 0.0)).sum()),
        # Private fixed in D (>=0.80) and ABSENT in both Ord (<0.05) and Den (==0)
        "priv_D_not_Ord_not_Den": int(((pD >= 0.80) & (pA < 0.05) & (gDen == 0.0)).sum()),
        # Relaxed (>=0.50 in Ord, <0.05 in D, ==0 in Den)
        "priv_Ord_ge50_not_D_not_Den": int(((pA >= 0.50) & (pD < 0.05) & (gDen == 0.0)).sum()),
    }
    if require_all_arch:
        nea_der = (gVin >= 0.5) | (gAlt >= 0.5)
        nea_both = (gVin >= 0.5) & (gAlt >= 0.5)
        nea_anc = (gVin == 0.0) & (gAlt == 0.0)
        der.update({
            # Population A stem: shared by D + Den + both Neanderthals, absent in Ord_AFR!
            "sh_D_Den_BothNea_not_Ord": int(((pD >= 0.80) & (gDen >= 0.5) & nea_both & (pA < 0.05)).sum()),
            "sh_D_Den_AnyNea_not_Ord": int(((pD >= 0.80) & (gDen >= 0.5) & nea_der & (pA < 0.05)).sum()),
            # Opposite (Ord is Pop A, D is outlier): shared by Ord + Den + Nea, absent in D!
            "sh_Ord_Den_BothNea_not_D": int(((pA >= 0.80) & (gDen >= 0.5) & nea_both & (pD < 0.05)).sum()),
            "sh_Ord_Den_AnyNea_not_D": int(((pA >= 0.80) & (gDen >= 0.5) & nea_der & (pD < 0.05)).sum()),
            # Shared by Ord + Nea (absent in D)
            "sh_Ord_AnyNea_not_D": int(((pA >= 0.80) & nea_der & (pD < 0.05)).sum()),
            # Shared by D + Nea (absent in Ord)
            "sh_D_AnyNea_not_Ord": int(((pD >= 0.80) & nea_der & (pA < 0.05)).sum()),
            # Population B stem: fixed/near-fixed in Ord (>=0.80), absent in D, Den, AND both Nea!
            "priv_Ord_not_D_Den_Nea": int(((pA >= 0.80) & (pD < 0.05) & (gDen == 0.0) & nea_anc).sum()),
            # Shared by (Den + Nea) absent in BOTH D and Ord (archaic stem!)
            "sh_Den_BothNea_not_Human": int(((gDen >= 0.5) & nea_both & (pD < 0.05) & (pA < 0.05)).sum()),
            # Shared by (D + Ord) absent in ALL archaics (modern human stem!)
            "sh_D_Ord_not_Arch": int(((pD >= 0.80) & (pA >= 0.80) & (gDen == 0.0) & nea_anc).sum()),
            # Private fixed in D, absent in Ord, Den, and Nea
            "priv_D_not_Ord_Den_Nea": int(((pD >= 0.80) & (pA < 0.05) & (gDen == 0.0) & nea_anc).sum()),
        })

    return {
        "label": label, "span_kb": round((off_hi - off_lo + 1)/1e3, 1),
        "L_callable": L_call, "skipped_tri": skipped_tri,
        "d_hc": round(d_hc, 5), "hc_fac": round(hc_fac, 4),
        "diffs": {k: round(v, 2) for k, v in diffs.items()},
        "per10kb": per10kb,
        "ages_uncal_ka": ages_uncal,
        "ages_cal_ka": ages_cal,
        "ages_lowmu_cal_ka": ages_lowmu_cal,
        "ord_pw_stats": ord_pw_stats,
        "derived_patterns": der,
    }

out = {
    "full_34kb_all3arch": analyze_region("Full 34.3 kb (0-34.3 kb, all 3 archaics)", 0, hi38 - lo38, True),
    "core_19kb_all3arch": analyze_region("Clean 19.3-kb core (15-34.3 kb, all 3 archaics)", 15000, hi38 - lo38, True),
    "patch_15kb_all3arch": analyze_region("Left 15-kb patch (0-15 kb, all 3 archaics)", 0, 14999, True),
    "full_34kb_denOnly": analyze_region("Full 34.3 kb (Den-only mask, exact Z4 match)", 0, hi38 - lo38, False),
    "core_19kb_denOnly": analyze_region("Clean 19.3-kb core (Den-only mask, exact Z4 match)", 15000, hi38 - lo38, False),
}

# Also compute 5-kb bins for spatial view
bins_out = []
edges = list(range(0, hi38 - lo38, 5000)) + [hi38 - lo38 + 1]
for b0, b1 in zip(edges[:-1], edges[1:]):
    r = analyze_region(f"{b0/1e3:.1f}-{b1/1e3:.1f}kb", b0, b1 - 1, True)
    bins_out.append({
        "bin": f"{b0/1e3:.1f}-{b1/1e3:.1f}", "L_call": r["L_callable"], "hc_fac": r["hc_fac"],
        "d_OrdA_D": r["per10kb"]["OrdA_D"], "d_OrdA_Den": r["per10kb"]["OrdA_Den"],
        "d_OrdA_Vin": r["per10kb"]["OrdA_Vin"], "d_D_Den": r["per10kb"]["D_Den"],
        "d_D_Vin": r["per10kb"]["D_Vin"], "d_OrdA_OrdA": r["per10kb"]["OrdA_OrdA"],
        "t_OrdA_D_cal": r["ages_cal_ka"]["OrdA_D"], "t_OrdA_Den_cal": r["ages_cal_ka"]["OrdA_Den"],
        "t_D_Den_cal": r["ages_cal_ka"]["D_Den"], "t_OrdA_Vin_cal": r["ages_cal_ka"]["OrdA_Vin"],
        "sh_D_Den_Nea": r["derived_patterns"]["sh_D_Den_BothNea_not_Ord"],
        "priv_Ord": r["derived_patterns"]["priv_Ord_not_D_Den_Nea"],
    })
out["bins_5kb"] = bins_out

json.dump(out, open(Z6 + "results/chr10_popB.json", "w"), indent=2)

for key in ("full_34kb_all3arch", "core_19kb_all3arch", "patch_15kb_all3arch"):
    r = out[key]
    print(f"\n=== {r['label']} | L_call={r['L_callable']} | d_HC={r['d_hc']} (hc_fac={r['hc_fac']}) ===")
    print("Calibrated split times (ka, human-chimp scaled) [uncal in brackets]:")
    for k in ("OrdA_D", "OrdA_Den", "OrdA_Vin", "OrdA_Alt", "D_Den", "D_Vin", "D_Alt", "Den_Vin", "Vin_Alt", "OrdA_OrdA", "OrdO_OrdO", "D_D"):
        print(f"  {k:10s}: {r['ages_cal_ka'][k]:7.1f} ka  [uncal {r['ages_uncal_ka'][k]:7.1f} ka]  ({r['per10kb'][k]:5.2f} diffs/10kb)")
    print("Ord_AFR within-cluster pairwise stats:", r["ord_pw_stats"])
    print("Derived-mutation patterns:", r["derived_patterns"])

print("\n=== 5-kb Spatial Profile (diffs/10kb & calibrated ka) ===")
print(f"{'Bin':10s} {'L_cal':>5s} {'hcFac':>5s} | {'dOrdD':>5s} {'dOrdDn':>6s} {'dOrdVn':>6s} {'dDDn':>5s} {'dDVn':>5s} {'dOO':>5s} | {'shDDN':>5s} {'prOrd':>5s}")
for b in bins_out:
    print(f"{b['bin']:10s} {b['L_call']:5d} {b['hc_fac']:5.2f} | {b['d_OrdA_D']:5.1f} {b['d_OrdA_Den']:6.1f} {b['d_OrdA_Vin']:6.1f} {b['d_D_Den']:5.1f} {b['d_D_Vin']:5.1f} {b['d_OrdA_OrdA']:5.1f} | {b['sh_D_Den_Nea']:5d} {b['priv_Ord']:5d}")
