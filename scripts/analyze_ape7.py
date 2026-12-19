#!/usr/bin/env python3
"""Ape check for the 7 oldest mystery ('neither') stretches (>= 6 Ma catalog age). Same logic as
catalog/ape_check/analyze_final.py + write_outputs.py. UNTESTED HYPOTHESIS WORK."""
import csv, json, glob, os, gzip, sys, numpy as np
from scipy.stats import binomtest
sys.path.insert(0, "/workspace/ghost-dna/catalog/ape_check")
from groups import define_groups
O = "/workspace/ghost-dna/catalog/mystery_134/"; SC = O + "ape7_scratch/"; A = "/workspace/ghost-dna/catalog/ape_check/"
G = "/workspace/ghost-dna/"; Y = G + "followup/stageY/"
IDS = ["34kb_afr10_ge50_chr5_99490000", "34kb_afr10_ge50_chr12_34526000", "34kb_afr10_ge50_chr14_88854000", "34kb_afr10_ge50_chr14_88890000",
       "34kb_afr08_ge65_chr18_14036000", "34kb_afr10_ge50_chr19_50490000", "20kb_afr10_ge42_chr21_24032000"]
cat = {r["id"]: r for r in csv.DictReader(open(G + "trace-zenodo/catalog203.tsv"), delimiter="\t")}
T2 = {}
for f in (G + "catalog/followup/results/check3_neither_tier2.jsonl", G + "catalog/results/tier2_verified.jsonl"):
    for l in open(f):
        x = json.loads(l); T2.setdefault(x["id"], x)
mut = json.load(open(G + "catalog/followup2/results/mut_local_divergence.json"))
base = mut["baseline_windows"]
BM = {k: float(np.mean([b[k] for b in base if b[k] == b[k]])) for k in ("d_HC", "d_HG", "d_CG", "d_HO")}
bb = []
for f in sorted(glob.glob(A + "epo_base/*.npz")):
    z = np.load(f); ok = (z["H"] > 0) & (z["B"] > 0); bb.append(float((z["H"][ok] != z["B"][ok]).sum()) / ok.sum())
BM["d_HB"] = float(np.mean(bb))
samples = json.load(open(SC + "haps/samples.json")); ns = len(samples)
meta = {}
for l in list(open(Y + "haplotype_slices/hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t"); meta[t[0]] = t[8]
    if "." in t[1]: meta[t[1].split(".", 1)[1]] = t[8]
ped = {}
for l in list(open(Y + "haplotype_slices/ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = t[6]
afr_s = np.array([(meta[s] == "AFRICA") if s in meta else (ped.get(s) == "AFR") for s in samples]); afr_h = np.repeat(afr_s, 2)
CODE = {"A": 65, "C": 67, "G": 71, "T": 84}
def div(z, x, y):
    ok = (z[x] > 0) & (z[y] > 0); n = int(ok.sum())
    return (float((z[x][ok] != z[y][ok]).sum()) / n if n else float("nan")), n
def anc_consensus(z):
    c, g, o = z["C"], z["G"], z["O"]; anc = np.zeros(len(c), np.uint8)
    m = (c > 0) & ((c == g) | (c == o)); anc[m] = c[m]
    m = (anc == 0) & (g > 0) & (g == o); anc[m] = g[m]
    m = (anc == 0) & (c > 0) & (g == 0) & (o == 0); anc[m] = c[m]
    return anc
def pol(cons_b, cons_o, apes, anc, sel):
    out = {}; ok = sel & (anc > 0)
    out["n_pol"] = int(ok.sum()); out["blk_ancestral"] = int((cons_b[ok] == anc[ok]).sum()); out["ord_ancestral"] = int((cons_o[ok] == anc[ok]).sum())
    for s in "CBGO":
        k = ok & (apes[s] > 0)
        out["blk_eq_" + s] = int((cons_b[k] == apes[s][k]).sum()); out["ord_eq_" + s] = int((cons_o[k] == apes[s][k]).sum()); out["n_" + s] = int(k.sum())
    return out
# segmental duplications (UCSC hg19 genomicSuperDups, local copy)
SD = []
for l in gzip.open(G + "catalog/superarchaic_overlap/ref/genomicSuperDups.txt.gz", "rt"):
    f = l.split("\t"); SD.append((f[1], int(f[2]), int(f[3])))
out = []
for nm in IDS:
    r = cat[nm]; j = T2[nm]
    z = dict(np.load(SC + "epo/%s.npz" % nm)); b38 = int(z["b38"])
    h = np.load(SC + "haps/%s.npz" % nm)
    H = np.unpackbits(h["H"], axis=1)[:, :2 * ns].astype(np.int8)[:, afr_h]
    pos = h["pos"]; ref = np.array([CODE.get(str(x), 0) for x in h["ref"]]); alt = np.array([CODE.get(str(x), 0) for x in h["alt"]])
    g = define_groups(H, float(r["f_blk_afr"]))
    pb = H[:, g["blk"]].mean(1); po = H[:, g["ord"]].mean(1)
    cons_b_s = np.where(pb >= 0.5, alt, ref); cons_o_s = np.where(po >= 0.5, alt, ref)
    diag_s = ((pb >= 0.65) & (po <= 0.15)) | ((pb <= 0.35) & (po >= 0.85))
    L = len(z["H"]); idx = pos - b38; inr = (idx >= 0) & (idx < L)
    epo_ok = int((z["H"] > 0).sum()) > 0
    cons_b = z["H"].copy(); cons_o = z["H"].copy()
    cons_b[idx[inr]] = cons_b_s[inr]; cons_o[idx[inr]] = cons_o_s[inr]
    diag = np.zeros(L, bool); diag[idx[inr & diag_s]] = True
    dbo = float(j["d_blk_ord"]); uncal = dbo * 0.10
    o = dict(id=nm, stretch="chr%s:%s" % (r["ch"], r["pos0"]), ch=int(r["ch"]), hg19_start=int(r["pos0"]), hg19_end=int(r["pos1"]),
             hg38_start=b38, hg38_end=int(r["e38"]), genes=j.get("genes") or "intergenic", d_blk_ord_per10kb=dbo, age_uncal_Ma=round(uncal, 2),
             hc_fac_catalog=j["hc_fac"], age_chimp_cal_catalog_Ma=j["t_blk_ord_cal_Ma"], f_blk_afr_catalog=float(j["f_blk_afr"]),
             catalog_segdup=j.get("segdup"), catalog_n_hc_aligned=j.get("n_hc"))
    ch = "chr" + r["ch"]; s0 = int(r["pos0"]); e0 = int(r["pos1"])
    o["ucsc_segdup_overlap_core"] = sum(1 for x in SD if x[0] == ch and x[2] > s0 and x[1] < e0)
    o["ucsc_segdup_within_50kb"] = sum(1 for x in SD if x[0] == ch and x[2] > s0 - 50000 and x[1] < e0 + 50000)
    o["epo_alignment_available"] = epo_ok
    d = {p: div(z, *p) for p in ("HC", "HB", "HG", "HO", "CG")}
    for p in ("HC", "HB", "HG", "HO", "CG"):
        o["d_" + p] = round(d[p][0], 5) if d[p][0] == d[p][0] else ""; o["n_" + p] = d[p][1]
    for s, p in (("chimp", "HC"), ("bonobo", "HB"), ("gorilla", "HG"), ("orangutan", "HO")):
        if o["d_" + p] == "" or d[p][1] < 3000:
            o["ratio_" + s] = ""; o["age_%s_cal_Ma" % s] = ""
        else:
            rt = d[p][0] / BM["d_" + p]; o["ratio_" + s] = round(rt, 3); o["age_%s_cal_Ma" % s] = round(uncal / rt, 2)
    o["f_blk_found"] = round(g["f_blk"], 3); o["n_blk_haps"] = int(g["blk"].sum()); o["n_ord_haps"] = int(g["ord"].sum())
    o["group_call_note"] = "ok" if abs(g["f_blk"] - float(j["f_blk_afr"])) <= 0.05 else "block group frequency differs from catalog by >0.05"
    o["n_diag_sites"] = int(diag_s.sum())
    if epo_ok:
        P = pol(cons_b, cons_o, z, anc_consensus(z), diag)
    else:
        P = {k: "" for k in ["n_pol", "blk_ancestral", "ord_ancestral"] + [a + b for b in "CBGO" for a in ("blk_eq_", "ord_eq_", "n_")]}
    o.update({"pol_" + k: v for k, v in P.items()})
    out.append(o)
def f(x): return float(x) if x not in ("", None) else np.nan
for o in out:
    flags = []
    if o["epo_alignment_available"]:
        gg, oo = f(o["ratio_gorilla"]), f(o["ratio_orangutan"])
        comb = np.nanmean([gg, oo]); o["ape_rate_ratio_gorilla_orang_mean"] = round(float(comb), 3)
        o["age_ape_cal_mean_Ma"] = round(float(np.nanmean([f(o["age_gorilla_cal_Ma"]), f(o["age_orangutan_cal_Ma"])])), 2)
        n = o["pol_n_pol"]; ba = o["pol_blk_ancestral"]; oa = o["pol_ord_ancestral"]
        o["blk_ancestral_frac"] = round(ba / n, 3) if n else ""
        o["ord_ancestral_frac"] = round(oa / n, 3) if n else ""
        o["pol_binom_p_blk_vs_half"] = round(binomtest(ba, n, 0.5).pvalue, 4) if n else ""
        if comb >= 1.25: flags.append("possible fast-mutating spot (gorilla/orangutan divergence >=1.25x baseline; ape-calibrated age drops >=20%)")
        elif comb >= 1.15: flags.append("mildly elevated ape divergence (1.15-1.25x baseline)")
        if comb <= 0.85: flags.append("low ape divergence (<=0.85x baseline; ape calibration raises age)")
        if n >= 10 and ba / n <= 0.25 and binomtest(ba, n, 0.5).pvalue < 0.05: flags.append("block version carries mostly new (derived) changes vs apes")
        if n >= 10 and ba / n >= 0.75: flags.append("POSSIBLE pre-human leftover: block version mostly ape-like ancestral")
        if n < 10: flags.append("too few diagnostic sites for polarization (%d)" % n)
        miss = [s for s, p in (("chimp", "HC"), ("bonobo", "HB"), ("gorilla", "HG"), ("orangutan", "HO")) if o["d_" + p] == "" or o["n_" + p] < 3000]
        if miss: flags.append("no usable " + "/".join(miss) + " alignment")
        if o["group_call_note"] != "ok": flags.append(o["group_call_note"])
        if n >= 10 and ba / n >= 0.75: v = "possible pre-human ape leftover"
        elif comb >= 1.25: v = "human-branch, but age partly inflated by faster local mutation"
        else: v = "human-branch, old ape-calibrated age survives"
    else:
        for k in ("ape_rate_ratio_gorilla_orang_mean", "age_ape_cal_mean_Ma", "blk_ancestral_frac", "ord_ancestral_frac", "pol_binom_p_blk_vs_half"): o[k] = ""
        flags.append("no Ensembl EPO primate alignment for this region (Ensembl: 'no alignment available for this region'); ape polarization and ape calibration not possible")
        v = "cannot be ape-checked: no primate alignment"
    if o["ucsc_segdup_overlap_core"]: flags.append("overlaps UCSC segmental duplication")
    o["flags"] = "; ".join(flags) if flags else "none"
    o["ape_check_verdict"] = v
cols = list(out[0])
with open(O + "ape_check_7_oldest.tsv", "w") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); w.writeheader(); w.writerows(out)
json.dump(dict(status="UNTESTED HYPOTHESIS", method="same as catalog/ape_check (analyze_final.py + write_outputs.py): Ensembl EPO primates, local ape divergence vs Stage Z9/followup2 baseline, outgroup polarization of deep vs ordinary African consensus at diagnostic sites",
               baseline_means=BM, rows=out), open(O + "ape_check_7_oldest.json", "w"), indent=1, default=str)
for o in out:
    print(o["stretch"], o["id"], "| uncal", o["age_uncal_Ma"], "cat", o["age_chimp_cal_catalog_Ma"], "| ratio C/B/G/O", o["ratio_chimp"], o["ratio_bonobo"], o["ratio_gorilla"], o["ratio_orangutan"],
          "| ape-cal", o["age_ape_cal_mean_Ma"], "| n", {p: o["n_" + p] for p in ("HC", "HB", "HG", "HO")}, "| f", o["f_blk_found"], o["f_blk_afr_catalog"], "diag", o["n_diag_sites"],
          "| pol n", o["pol_n_pol"], "blkAnc", o["pol_blk_ancestral"], "ordAnc", o["pol_ord_ancestral"], "| C", o["pol_blk_eq_C"], o["pol_ord_eq_C"], o["pol_n_C"], "B", o["pol_blk_eq_B"], o["pol_ord_eq_B"],
          "G", o["pol_blk_eq_G"], o["pol_ord_eq_G"], "O", o["pol_blk_eq_O"], o["pol_ord_eq_O"], "| segdup", o["ucsc_segdup_overlap_core"], "|", o["ape_check_verdict"], "|", o["flags"])
