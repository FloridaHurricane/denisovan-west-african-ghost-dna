# Stage Y part 1 (UNTESTED-HYPOTHESIS WORK): copies of chr10 haplotype D (hg38 64,664,651-64,698,911) in every HGDP population + 1000 Genomes, from gnomAD HGDP+1KG phased v2 (GRCh38).
import json, numpy as np, collections, math, sys
Y = "/workspace/ghost-dna/followup/stageY/"; SC = Y + "scratch/"; X = "/workspace/ghost-dna/followup/stageX/"
T0, T1 = 64664651, 64698911
z = np.load(SC + "reg/chr10_D.npz"); samples = json.load(open(SC + "reg/samples.json")); ns = len(samples); pos = z["pos"]; ref = z["ref"]; alt = z["alt"]
Hall = np.unpackbits(z["H"], axis=1)[:, :2 * ns].astype(np.int8)       # sites x haplotypes (ALT=1)
# ---- sample metadata
meta = {}; lib = {}
for l in list(open(SC + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t"); rec = dict(pop=t[5], region=t[8], lat=t[6], lon=t[7]); meta[t[0]] = rec
    if "." in t[1]: meta[t[1].split(".", 1)[1]] = rec
ped = {}
for l in list(open(SC + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = (t[5], t[6])
kg2504 = set(np.load("/workspace/ghost-dna/followup/stageV/results/D_haps.npz", allow_pickle=True)["samples"].tolist())
SUP = {"AFR": "AFRICA", "EUR": "EUROPE", "EAS": "EAST_ASIA", "SAS": "CENTRAL_SOUTH_ASIA", "AMR": "AMERICA"}
info = []   # per sample: (dataset, pop, region)
for s in samples:
    if s in meta: info.append(("HGDP", meta[s]["pop"], meta[s]["region"]))
    elif s in ped and s in kg2504: info.append(("1KG", ped[s][0], "1KG_" + ped[s][1]))
    elif s in ped: info.append(("1KG_related", ped[s][0], "1KG_" + ped[s][1]))
    else: info.append(("unknown", "NA", "NA"))
print("sample sets", collections.Counter(i[0] for i in info))
# ---- D score from the 83 D-specific SNVs (Stage X), calibrated on 1000G
DS = json.load(open(X + "results/D_specific_sites_hg38.json")); dmap = {d["pos"]: d for d in DS}
rows = []; ind = []
for i, (p, r_, a_) in enumerate(zip(pos, ref, alt)):
    d = dmap.get(int(p))
    if d is None: continue
    if {r_, a_} != {d["ref"], d["alt"]}: continue
    rows.append(i); ind.append(1 if a_ == d["Dallele"] else 0)
rows = np.array(rows); ind = np.array(ind); print("D-specific sites present", len(rows), "of", len(DS))
M = (Hall[rows] == ind[:, None]).astype(np.float32); score = M.mean(0)          # fraction of D-specific alleles on each haplotype
isD = score >= 0.8; part = (score > 0.2) & (score < 0.8)
hap_info = [info[h // 2] for h in range(2 * ns)]
cal = {}
for sp in ("AFR", "AMR", "EUR", "EAS", "SAS"):
    m = np.array([h[0] == "1KG" and h[2] == "1KG_" + sp for h in hap_info]); cal[sp] = [int((isD & m).sum()), int(m.sum()), int((part & m).sum())]
print("1000G (2,504) D haplotypes [D, n, partial]", cal, "(Stage V: AFR 171/1322, AMR 12/694, EUR/EAS/SAS 0)")
# ---- score histogram to document the threshold
hist, edges = np.histogram(score, bins=np.linspace(0, 1, 21)); print("score histogram (20 bins 0-1):", hist.tolist())
# ---- archaic mismatch per haplotype over tract sites
tr = (pos >= T0) & (pos <= T1)
def amm(t):
    g = z[t]; ok = tr & (g >= 0); f = g[ok] / 2.0
    return np.abs(Hall[ok].astype(np.float32) - f[:, None]).mean(0), int(ok.sum())
mden, nden = amm("den"); mvin, nvin = amm("vin")
okb = tr & (z["den"] >= 0) & (z["vin"] >= 0)
print("tract sites", int(tr.sum()), "called den", nden, "vin", nvin)
Dmask = isD; med_den = float(np.median(mden)); med_vin = float(np.median(mvin))
print("mean mismatch to Den (D haps) %.3f, non-D %.3f ; to Vin (D) %.3f, non-D %.3f" % (mden[isD].mean(), mden[~isD].mean(), mvin[isD].mean(), mvin[~isD].mean()))
# generic Denisova-like rule: far closer to Den than typical and closer to Den than Vindija
DL = (mden < 0.6 * np.median(mden)) & (mden < 0.7 * mvin)
print("generic DL rule haps", int(DL.sum()), "overlap with D", int((DL & isD).sum()), "DL not D", int((DL & ~isD).sum()))
# ---- tables
def wilson(k, n, zq=1.96):
    if n == 0: return [None, None]
    p = k / n; d = 1 + zq * zq / n; c = (p + zq * zq / (2 * n)) / d; h = zq * math.sqrt(p * (1 - p) / n + zq * zq / (4 * n * n)) / d; return [max(0, c - h), min(1, c + h)]
def table(keyf, datasets):
    out = {}
    for h in range(2 * ns):
        if hap_info[h][0] not in datasets: continue
        k = keyf(hap_info[h]); o = out.setdefault(k, dict(n_hap=0, D=0, partial=0, D_hom_ind=0, n_ind=0, den_min=9, den_p5=[], vin_min=9)); o["n_hap"] += 1; o["D"] += int(isD[h]); o["partial"] += int(part[h]); o["den_p5"].append(float(mden[h]))
    for k, o in out.items():
        o["n_ind"] = o["n_hap"] // 2; arr = np.array(o.pop("den_p5")); o["den_mismatch_min"] = float(arr.min()); o["den_mismatch_median"] = float(np.median(arr)); o["den_mismatch_p5"] = float(np.percentile(arr, 5)); o["D_freq"] = o["D"] / o["n_hap"]; o["D_95ci"] = wilson(o["D"], o["n_hap"]); o.pop("vin_min"); o.pop("den_min")
    return out
hp = table(lambda i: i[1], ("HGDP",)); hr = table(lambda i: i[2], ("HGDP",)); kg = table(lambda i: i[2], ("1KG",)); kgp = table(lambda i: i[1], ("1KG",))
# homozygous individuals
hom = collections.Counter()
for s_i, s in enumerate(samples):
    if info[s_i][0] == "HGDP" and isD[2 * s_i] and isD[2 * s_i + 1]: hom[info[s_i][2]] += 1
# population -> region for HGDP
pop_region = {i[1]: i[2] for i in info if i[0] == "HGDP"}
for k, o in hp.items(): o["region"] = pop_region[k]
res = dict(note="Haplotype D = >=80% D-specific alleles at the 83 Stage-X sites (hg38 chr10:64,664,651-64,698,911). Untested-hypothesis work.", n_samples=dict(collections.Counter(i[0] for i in info)), n_D_sites=int(len(rows)), score_hist=hist.tolist(), calibration_1000G=cal, HGDP_by_region=hr, HGDP_by_population=hp, HGDP_homozygous_D=dict(hom), KG_by_superpop=kg, KG_by_pop=kgp,
    archaic=dict(tract_sites=int(tr.sum()), den_called=nden, vin_called=nvin, mean_mismatch_den_D=float(mden[isD].mean()), mean_mismatch_den_nonD=float(mden[~isD].mean()), mean_mismatch_vin_D=float(mvin[isD].mean()), mean_mismatch_vin_nonD=float(mvin[~isD].mean()), generic_DL_n=int(DL.sum()), generic_DL_and_D=int((DL & isD).sum()), generic_DL_not_D_by_dataset=dict(collections.Counter(hap_info[h][2] for h in np.where(DL & ~isD)[0]))))
# Oceania detail: best Den-like haplotype and any partial D
oc = [h for h in range(2 * ns) if hap_info[h][0] == "HGDP" and hap_info[h][2] == "OCEANIA"]
res["oceania_detail"] = dict(n_hap=len(oc), max_D_score=float(score[oc].max()), n_score_gt_0p5=int((score[oc] > 0.5).sum()), n_score_gt_0p2=int((score[oc] > 0.2).sum()), den_mismatch_min=float(mden[oc].min()), den_mismatch_p1=float(np.percentile(mden[oc], 1)), den_mismatch_median=float(np.median(mden[oc])), den_mismatch_D_haps_mean=float(mden[isD].mean()), n_hap_den_below_0p10=int((mden[oc] < 0.10).sum()), n_hap_den_below_D_max=int((mden[oc] <= mden[isD].max()).sum()), by_population={p: dict(n=hp[p]["n_hap"], D=hp[p]["D"], den_min=hp[p]["den_mismatch_min"]) for p in hp if hp[p]["region"] == "OCEANIA"})
res["D_den_mismatch_range"] = [float(mden[isD].min()), float(mden[isD].max())]
json.dump(res, open(Y + "results/stageY_hgdp_D.json", "w"), indent=1)
np.savez_compressed(Y + "results/hap_scores_chr10D.npz", score=score.astype(np.float16), mden=mden.astype(np.float32), mvin=mvin.astype(np.float32), region=np.array([h[2] for h in hap_info]), dataset=np.array([h[0] for h in hap_info]), pop=np.array([h[1] for h in hap_info]))
print("\nHGDP by region [n_hap, D copies, homozygous-D individuals]:")
for k, o in sorted(hr.items()): print("  %-20s n_hap %4d  D %3d  partial %2d  hom %d  den_min %.3f" % (k, o["n_hap"], o["D"], o["partial"], hom.get(k, 0), o["den_mismatch_min"]))
print("Oceania:", json.dumps(res["oceania_detail"])[:1200])
print("HGDP pops with D>0:", {k: (o["D"], o["n_hap"]) for k, o in hp.items() if o["D"] > 0})
