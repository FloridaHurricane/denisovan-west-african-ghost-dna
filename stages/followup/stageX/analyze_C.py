# Stage X part C analysis: do any NYGC 30x SV calls tag haplotype D? And pick D-specific SNV alleles (hg38) for the read-level allele-balance test.
import gzip, json, collections, numpy as np
X = "/workspace/ghost-dna/followup/stageX/"; SC = X + "scratch/"; V = "/workspace/ghost-dna/followup/stageV/results/"; Wd = "/workspace/ghost-dna/followup/stageW/results/"
H = json.load(open(SC + "headers.json")); S3202 = H["ens"]; print("panel10==panel1", H["panelchr10"]==H["panelchr1"], "panel==ens order", H["panelchr10"]==S3202, "same set", set(H["panelchr10"])==set(S3202))
zz = np.load(V + "D_haps.npz", allow_pickle=True); samp2504 = [str(s) for s in zz["samples"]]; isD = zz["isD"]; Dg = isD[0::2].astype(int) + isD[1::2].astype(int)
IXS = {k: np.array([{s: i for i, s in enumerate(v)}[s_] for s_ in samp2504]) for k, v in (("ens", H["ens"]), ("panel", H["panelchr10"]))}; ix = None
ped = {l.split()[1]: l.split()[5:7] for l in open(Wd.replace("results/", "") + "../stageW/results/stageW_30x_sample_plan.tsv") if False}
panel = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:3] for l in open("/workspace/ghost-dna/followup/stageV/results/../../stageT/scratch/panel.txt")} if False else None
REG = json.load(open(X + "results/regions_hg38.json")); T0, T1 = 64664651, 64698911
def r2(a, b):
    a = a.astype(float); b = b.astype(float)
    return 0.0 if a.std() == 0 or b.std() == 0 else float(np.corrcoef(a, b)[0, 1] ** 2)
# population labels (phase 3 panel from IGSR, re-derived from the Stage W ped table)
import pandas as pd
ped = pd.read_csv("/workspace/ghost-dna/followup/stageX/scratch/ped.txt", sep=" ").set_index("SampleID")
pop = np.array([ped.loc[s, "Population"] for s in samp2504]); sup = np.array([ped.loc[s, "Superpopulation"] for s in samp2504])
groups = {"YRI": pop == "YRI", "LWK": pop == "LWK", "AFR": sup == "AFR", "nonAFR": sup != "AFR", "ALL": np.ones(len(pop), bool)}
def dosage(f, sep):
    out = np.zeros(len(S3202), np.int8)
    for i, g in enumerate(f[9:9 + len(S3202)]):
        a = g.split(":")[0].replace("|", "/").split("/"); out[i] = sum(1 for x in a if x not in ("0", "."))
    return out
def info(f, k):
    for x in f[7].split(";"):
        if x.startswith(k + "="): return x.split("=", 1)[1]
res = dict(note="Individual-level genotype r2 and carrier concordance between haplotype D copies (0/1/2, Stage V definition) and NYGC 30x SV genotypes, 2,504 phase 3 individuals.", svs={}, other_loci={})
def sv_stats(f, region, src):
    d = dosage(f, "/")[IXS[src]]; pos = int(f[1]); end = int(info(f, "END") or pos + len(f[3]) - 1); svt = info(f, "SVTYPE") or f[4].strip("<>")
    rec = dict(id=f[2], pos=pos, end=end, svtype=svt, alt=f[4][:20], n_carriers_2504=int((d > 0).sum()), overlaps_tract=bool(pos <= T1 and end >= T0), region=region, DcopiesAmongCarriers=[int(((d > 0) & (Dg == k)).sum()) for k in (0, 1, 2)], carriersInD=int(((d > 0) & (Dg > 0)).sum()), D_carriers_with_SV=int(((d > 0) & (Dg > 0)).sum()), D_carriers_total=int((Dg > 0).sum()))
    for gn, m in groups.items():
        rec[gn] = dict(geno_r2=round(r2(Dg[m], d[m]), 4), table_D012_x_SV012=[[int(((Dg[m] == i) & (np.minimum(d[m], 2) == j)).sum()) for j in (0, 1, 2)] for i in (0, 1, 2)])
    return rec
for src in ("ens", "panel"):
    for nm in ("main", "d122", "a153"):
        for l in gzip.open(SC + "%s_%s.vcf.gz" % (src, nm)):
            f = l.decode().rstrip("\n").split("\t")
            if len(f) < 10: continue
            if src == "panel" and not (f[4].startswith("<") or len(f[3]) > 50 or len(f[4]) > 50): continue
            rec = sv_stats(f, nm, src); key = src + ":" + f[2] + ":" + f[1]
            (res["svs"] if nm == "main" else res["other_loci"])[key] = rec
print("n SV records", len(res["svs"]), "other-loci", len(res["other_loci"]))
mx = max(((r["AFR"]["geno_r2"], k) for k, r in res["svs"].items() if r["n_carriers_2504"] >= 5), default=None); print("max AFR genotype r2 (>=5 carriers)", mx)
for k, r in sorted(res["svs"].items(), key=lambda kv: kv[1]["pos"]):
    if r["overlaps_tract"] or r["n_carriers_2504"] >= 100 or r["D_carriers_with_SV"] > 0 and r["n_carriers_2504"] >= 5:
        print(k[:34], r["svtype"], r["pos"], r["end"], "carriers", r["n_carriers_2504"], "in-tract", r["overlaps_tract"], "r2 AFR/YRI/LWK/ALL", r["AFR"]["geno_r2"], r["YRI"]["geno_r2"], r["LWK"]["geno_r2"], r["ALL"]["geno_r2"], "SV carriers by Dcopies", r["DcopiesAmongCarriers"], "of D carriers", r["D_carriers_total"])
print("other loci", [(k[:30], r["svtype"], r["pos"], r["end"], r["n_carriers_2504"], r["DcopiesAmongCarriers"]) for k, r in res["other_loci"].items() if r["n_carriers_2504"] >= 1][:20])
res["max_AFR_geno_r2_ge5carriers"] = mx
# D-specific SNVs (hg38) in the tract from the phased 30x panel
sites = []
homD = (Dg == 2); non = (Dg == 0) & (sup == "AFR")
for l in gzip.open(SC + "panel_main.vcf.gz"):
    f = l.decode().rstrip("\n").split("\t")
    if len(f) < 10 or len(f[3]) != 1 or len(f[4]) != 1: continue
    p = int(f[1])
    if not (T0 <= p <= T1): continue
    d = dosage(f, "|")[IXS["panel"]]
    if (d[homD] == 2).all() or (d[homD] == 0).all():
        dal = 1 if (d[homD] == 2).all() else 0
        nf = (d[non] / 2.0).mean() if dal else 1 - (d[non] / 2.0).mean()
        allD = (d[Dg == 1] > 0)  # hets
        if nf <= 0.05: sites.append(dict(pos=p, ref=f[3], alt=f[4], Dallele=f[4] if dal else f[3], other=f[3] if dal else f[4], freq_in_AFR_nonD=round(float(nf), 4)))
print("D-specific SNVs in tract", len(sites), "from homD n =", int(homD.sum()))
res["D_specific_sites_hg38"] = sites; res["n_homD_2504"] = int(homD.sum()); res["n_D_carriers_2504"] = int((Dg > 0).sum())
json.dump(res, open(X + "results/stageX_30x_sv.json", "w"), indent=1)
json.dump(sites, open(X + "results/D_specific_sites_hg38.json", "w"))
