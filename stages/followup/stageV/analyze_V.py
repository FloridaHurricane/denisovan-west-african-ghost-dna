# Stage V analysis (UNTESTED-HYPOTHESIS WORK): does the Stage T Denisova-like haplotype class D (chr10:66.424-66.459 Mb, hg19)
# tag a 1000 Genomes phase 3 structural variant? D is rebuilt exactly as in Stage T (average-linkage clusters of
# AA-polarised SNP haplotypes in 66,424,000-66,484,000; cut at 40 mismatches) and checked against Stage T's published counts.
import gzip, json, collections, numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
V = "/workspace/ghost-dna/followup/stageV/"; SC = V + "scratch/"; T = "/workspace/ghost-dna/followup/stageT/results/"
HD = json.load(open(SC + "headers.json")); samples = HD["kg10"]; assert HD["sv"] == samples
panel = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:3] for l in open(SC + "panel.txt") if not l.startswith("sample")}
pop = np.array([panel[s][0] for s in samples]); sup = np.array([panel[s][1] for s in samples]); N = len(samples)
hpop = np.repeat(pop, 2); hsup = np.repeat(sup, 2)
def recs(nm):
    for l in gzip.open(SC + nm + ".vcf.gz"):
        f = l.decode().rstrip("\n").split("\t")
        if len(f) >= 9 + N: yield f
def info(f, k):
    for x in f[7].split(";"):
        if x.startswith(k + "="): return x.split("=", 1)[1]
    return None
def haps(f):  # (2N,) allele index per haplotype
    h = np.empty(2 * N, np.int16)
    for i, g in enumerate(f[9:9 + N]):
        a, b = g.split(":")[0].split("|"); h[2 * i] = int(a); h[2 * i + 1] = int(b)
    return h
# ---- rebuild D
CORE = (66424000, 66484000); H = []; P = []
for f in recs("kg_chr10_66"):
    p = int(f[1])
    if not (CORE[0] <= p <= CORE[1]) or len(f[3]) != 1 or len(f[4]) != 1 or "VT=SNP" not in f[7]: continue
    aa = (info(f, "AA") or "")[:1]
    if not aa.isupper() or aa not in (f[3], f[4]): continue
    h = haps(f).astype(np.int8)
    if aa != f[3]: h = 1 - h
    if 0 < h.sum() < 2 * N: H.append(h); P.append(p)
H = np.array(H); print("core SNPs", len(P), "(Stage T: 1638)")
X = H.T.astype(np.float32); Dm = X @ (1 - X).T + (1 - X) @ X.T; np.fill_diagonal(Dm, 0)
cl = fcluster(linkage(squareform(Dm.astype(np.float64), checks=False), "average"), 40, "distance")
tab = []
for c in np.unique(cl):
    m = cl == c; cnt = collections.Counter(hsup[m])
    if m.sum() >= 5: tab.append((int(c), int(m.sum()), dict(cnt)))
tab.sort(key=lambda r: -r[1]); print("clusters >=5:", tab[:15])
# D = African-restricted clusters (no EUR/EAS/SAS haplotypes) whose union reproduces Stage T's D counts
TJ = json.load(open(T + "stageT_chr10_locus.json"))
cand = [int(c) for c in TJ["Dclusters"]]  # same data + same algorithm -> same cluster ids; verified below against Stage T counts
broad = [c for c, n, cnt in tab if not any(cnt.get(s, 0) for s in ("EUR", "EAS", "SAS")) and cnt.get("AFR", 0) >= 0.8 * n]
print("African-restricted clusters (broad)", broad)
isD = np.isin(cl, cand); bysup = {s: [int(isD[hsup == s].sum()), int((hsup == s).sum())] for s in ("AFR", "AMR", "EUR", "EAS", "SAS")}
print("candidate D clusters", cand, "n_D", int(isD.sum()), bysup, "Stage T:", TJ["n_D"], TJ["D_freq_by_sup"])
match_pop = {p_: [int(isD[hpop == p_].sum()), int((hpop == p_).sum())] == TJ["D_freq_by_pop"][p_] for p_ in TJ["D_freq_by_pop"]}
print("per-pop match with Stage T:", sum(match_pop.values()), "/", len(match_pop))
sidx = {s: i for i, s in enumerate(samples)}
den_ok = {s: [bool(isD[2 * sidx[s]]), bool(isD[2 * sidx[s] + 1])] == v["carries_D"] for s, v in TJ["DEN_individuals"].items()}
print("DEN individuals carries_D match:", den_ok)
# ---- SV LD with D
def r2(a, b):
    a = a.astype(float); b = b.astype(float)
    if a.std() == 0 or b.std() == 0: return 0.0
    return float(np.corrcoef(a, b)[0, 1] ** 2)
groups = {"YRI": pop == "YRI", "LWK": pop == "LWK", "AFR": sup == "AFR", "nonAFR": sup != "AFR", "ALL": np.ones(N, bool)}
Dg = isD[0::2].astype(int) + isD[1::2].astype(int)
out = dict(core_snps=len(P), D_clusters=cand, n_D_haps=int(isD.sum()), D_by_sup=bysup, stageT_pop_match=f"{sum(match_pop.values())}/{len(match_pop)}", stageT_DEN_match=den_ok, D_tract_hg19=[66424408, 66458668], svs={})
for f in recs("sv_chr10_66"):
    p = int(f[1]); end = int(info(f, "END") or p + len(f[3]) - 1); h = haps(f); sv = (h > 0).astype(int)
    g = sv[0::2] + sv[1::2]; rec = dict(id=f[2], pos=p, end=end, svtype=info(f, "SVTYPE"), alt=f[4], overlaps_D_tract=bool(p <= 66458668 and end >= 66424408), n_carrier_haps=int(sv.sum()))
    for gn, m in groups.items():
        hm = np.repeat(m, 2); a = isD[hm]; b = sv[hm].astype(bool)
        ct = [[int((a & b).sum()), int((a & ~b).sum())], [int((~a & b).sum()), int((~a & ~b).sum())]]
        rec[gn] = dict(hap_r2=round(r2(a, b), 4), geno_r2=round(r2(Dg[m], g[m]), 4), hap_table_Dsv_DnoSV_noDsv_noDnoSV=ct,
                       frac_D_haps_with_SV=round(ct[0][0] / max(1, a.sum()), 4), frac_SV_haps_on_D=round(ct[0][0] / max(1, b.sum()), 4),
                       geno_table_D0_1_2_by_SV0_1_2=[[int(((Dg[m] == i) & (g[m] == j)).sum()) for j in (0, 1, 2)] for i in (0, 1, 2)])
    out["svs"][f[2]] = rec
    print(f[2][:30], p, end, rec["svtype"], "carrier haps", rec["n_carrier_haps"], "overlapD", rec["overlaps_D_tract"], {gn: (rec[gn]["hap_r2"], rec[gn]["hap_table_Dsv_DnoSV_noDsv_noDnoSV"][0][0]) for gn in ("YRI", "LWK", "AFR", "nonAFR")})
# ---- other two Stage T DEN loci: SV overlap + carriers among the Stage T DEN individuals
DENI = {"chr1_153": ["NA18489", "NA18504", "NA19200"], "chr10_122": ["NA19238", "NA19320"]}
oth = json.load(open(T + "stageT_other_loci_perDENhap.json")); out["other_loci_perDENhap_keys"] = list(oth)[:10]
out["other_loci"] = {}
for nm, win in (("chr10_122", (122380000, 122460000)), ("chr1_153", (153430000, 153510000))):
    L = []
    for f in recs("sv_" + nm):
        p = int(f[1]); end = int(info(f, "END") or p); h = haps(f); car = [samples[i // 2] for i in np.where(h > 0)[0]]
        L.append(dict(id=f[2], pos=p, end=end, svtype=info(f, "SVTYPE"), n_carrier_haps=int((h > 0).sum()), carrier_pops=dict(collections.Counter(pop[sidx[s]] for s in car)), DEN_individuals_carrying=[s for s in car if s in sum(DENI.values(), [])]))
    out["other_loci"][nm] = dict(window_hg19=win, svs=L)
    print(nm, [(d["id"][:22], d["pos"], d["end"], d["svtype"], d["n_carrier_haps"], d["DEN_individuals_carrying"]) for d in L])
json.dump(out, open(V + "results/stageV_chr10_sv.json", "w"), indent=1)
np.savez_compressed(V + "results/D_haps.npz", isD=isD, samples=np.array(samples))
# ---- which haplotype clusters carry the in-tract SVs (D vs other African-restricted clusters vs common clusters)
for f in recs("sv_chr10_66"):
    rec = out["svs"][f[2]]
    if not rec["overlaps_D_tract"] and rec["n_carrier_haps"] < 50: continue
    car = np.where(haps(f) > 0)[0]
    rec["carrier_hap_clusters"] = {"D": int(isD[car].sum()), "other_African_restricted": int(np.isin(cl[car], [c for c in broad if c not in cand]).sum()), "other": int((~np.isin(cl[car], broad)).sum())}
    print("clusters of carriers", f[2][:28], rec["carrier_hap_clusters"])
out["max_hap_r2_with_D"] = {gn: max((r[gn]["hap_r2"], k) for k, r in out["svs"].items()) for gn in groups}
print("max r2", out["max_hap_r2_with_D"])
json.dump(out, open(V + "results/stageV_chr10_sv.json", "w"), indent=1)
