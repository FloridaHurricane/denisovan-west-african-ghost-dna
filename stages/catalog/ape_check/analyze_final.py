#!/usr/bin/env python3
"""Ape check for the 34 Denisovan-looking catalog stretches: ape divergence, ape-calibrated ages, and
outgroup polarization of the block vs ordinary African versions. UNTESTED HYPOTHESIS WORK."""
import csv, json, glob, os, numpy as np
from groups import define_groups
A = "/workspace/ghost-dna/catalog/ape_check/"; G = "/workspace/ghost-dna/"; Y = G + "followup/stageY/"
rows = [r for r in csv.DictReader(open(G + "trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
t2 = {}
for l in open(G + "catalog/results/tier2_verified.jsonl"):
    j = json.loads(l); t2[(str(j["ch"]), int(j["pos0"]))] = j
mut = json.load(open(G + "catalog/followup2/results/mut_local_divergence.json"))
base = mut["baseline_windows"]
BM = {k: float(np.mean([b[k] for b in base if b[k] == b[k]])) for k in ("d_HC", "d_HG", "d_CG", "d_HO")}
BSD = {k: float(np.std([b[k] for b in base if b[k] == b[k]], ddof=1)) for k in ("d_HC", "d_HG", "d_HO")}
bb = []
for f in sorted(glob.glob(A + "epo_base/*.npz")):
    z = np.load(f); ok = (z["H"] > 0) & (z["B"] > 0); bb.append(float((z["H"][ok] != z["B"][ok]).sum()) / ok.sum())
BM["d_HB"] = float(np.mean(bb)); BSD["d_HB"] = float(np.std(bb, ddof=1)); NBASE_B = len(bb)
samples = json.load(open(A + "haps/samples.json")); ns = len(samples)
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
def anc_consensus(z):  # same rule as catalog tier2_verify.fetch_epo_hg19
    c, g, o = z["C"], z["G"], z["O"]; anc = np.zeros(len(c), np.uint8)
    m = (c > 0) & ((c == g) | (c == o)); anc[m] = c[m]
    m = (anc == 0) & (g > 0) & (g == o); anc[m] = g[m]
    m = (anc == 0) & (c > 0) & (g == 0) & (o == 0); anc[m] = c[m]
    return anc
def pol(cons_b, cons_o, apes, anc, sel):
    """at diagnostic sites sel: count where block version / ordinary version carries the ancestral allele"""
    out = {}
    ok = sel & (anc > 0)
    out["n_pol"] = int(ok.sum())
    out["blk_ancestral"] = int((cons_b[ok] == anc[ok]).sum())
    out["ord_ancestral"] = int((cons_o[ok] == anc[ok]).sum())
    for s in "CBGO":
        k = ok & (apes[s] > 0)
        out["blk_eq_" + s] = int((cons_b[k] == apes[s][k]).sum()); out["ord_eq_" + s] = int((cons_o[k] == apes[s][k]).sum()); out["n_" + s] = int(k.sum())
    return out
res_rows = []; pol_store = {}
def run_one(nm, r, epo_file, hap_file, span=None):
    z = dict(np.load(epo_file)); b38 = int(z["b38"])
    j = t2[(r["ch"], int(r["pos0"]))]
    d = {p: div(z, *p) for p in ("HC", "HB", "HG", "HO", "CG")}
    h = np.load(hap_file)
    H = np.unpackbits(h["H"], axis=1)[:, :2 * ns].astype(np.int8)[:, afr_h]
    pos = h["pos"]
    keep = np.ones(len(pos), bool)
    if span: keep = (pos >= span[0]) & (pos <= span[1])
    H = H[keep]; pos = pos[keep]
    ref = np.array([CODE.get(str(x), 0) for x in h["ref"]])[keep]; alt = np.array([CODE.get(str(x), 0) for x in h["alt"]])[keep]
    g = define_groups(H, float(r["f_blk_afr"]))
    pb = H[:, g["blk"]].mean(1); po = H[:, g["ord"]].mean(1)
    cons_b_s = np.where(pb >= 0.5, alt, ref); cons_o_s = np.where(po >= 0.5, alt, ref)
    diag_s = ((pb >= 0.65) & (po <= 0.15)) | ((pb <= 0.35) & (po >= 0.85))
    L = len(z["H"]); idx = pos - b38; inr = (idx >= 0) & (idx < L)
    cons_b = z["H"].copy(); cons_o = z["H"].copy()
    cons_b[idx[inr]] = cons_b_s[inr]; cons_o[idx[inr]] = cons_o_s[inr]
    diag = np.zeros(L, bool); diag[idx[inr & diag_s]] = True
    anc = anc_consensus(z)
    P = pol(cons_b, cons_o, z, anc, diag)
    # fixed human-reference differences from chimp: is the reference (mostly ordinary) carrying derived alleles?
    return z, d, g, P, int(diag_s.sum()), j
out = []
for r in rows:
    nm = r["id"]
    z, d, g, P, ndiag, j = run_one(nm, r, A + "epo/%s.npz" % nm, A + "haps/%s.npz" % nm)
    dbo = float(r["d_blk_ord"]); uncal = dbo * 0.10
    o = dict(id=nm, ch=int(r["ch"]), hg19_start=int(r["pos0"]), hg19_end=int(r["pos1"]), hg38_start=int(r["b38"]), hg38_end=int(r["e38"]),
             window_kb=int(r["pos1"]) - int(r["pos0"]), d_blk_ord_per10kb=dbo, age_uncal_Ma=round(uncal, 2),
             hc_fac_catalog=j["hc_fac"], age_chimp_cal_catalog_Ma=j["t_blk_ord_cal_Ma"], f_blk_afr_catalog=float(r["f_blk_afr"]))
    for p in ("HC", "HB", "HG", "HO", "CG"):
        o["d_" + p] = round(d[p][0], 5) if d[p][0] == d[p][0] else ""; o["n_" + p] = d[p][1]
    for s, p in (("chimp", "HC"), ("bonobo", "HB"), ("gorilla", "HG"), ("orangutan", "HO")):
        if o["d_" + p] == "" or d[p][1] < 3000:
            o["ratio_" + s] = ""; o["age_%s_cal_Ma" % s] = ""
        else:
            rt = d[p][0] / BM["d_" + p]; o["ratio_" + s] = round(rt, 3); o["age_%s_cal_Ma" % s] = round(uncal / rt, 2)
    o["f_blk_found"] = round(g["f_blk"], 3); o["n_blk_haps"] = int(g["blk"].sum()); o["n_ord_haps"] = int(g["ord"].sum())
    o["group_call_note"] = "ok" if abs(g["f_blk"] - float(r["f_blk_afr"])) <= 0.05 else "block group frequency differs from catalog by >0.05"
    o["n_diag_sites"] = ndiag
    o.update({"pol_" + k: v for k, v in P.items()})
    o["catalog_anc_ret_den"] = j.get("anc_ret_den"); o["catalog_der_den_only"] = j["der_den_only"]; o["genes"] = j["genes"]
    out.append(o)
# block D sanity on the Stage Z4 / followup2 tract
z = dict(np.load(A + "epo/blockD_Z4.npz")); dd = {p: div(z, *p) for p in ("HC", "HB", "HG", "HO", "CG")}
rD = [r for r in rows if r["id"] == "34kb_afr10_ge50_chr10_66426000"][0]
z2, d2, g2, P2, nd2, j2 = run_one("blockD", rD, A + "epo/blockD_Z4.npz", A + "haps/34kb_afr10_ge50_chr10_66426000.npz", span=(64664651, 64698911))
unc = 3.415
san = dict(tract="chr10 block D, Stage Z4 tract hg19 66,424,408-66,458,668 / hg38 64,664,651-64,698,911",
    d={p: [round(dd[p][0], 5), dd[p][1]] for p in dd},
    prior_followup2=mut["blockD"],
    gorilla_ratio=round(dd["HG"][0] / BM["d_HG"], 3), orangutan_ratio=round(dd["HO"][0] / BM["d_HO"], 3), chimp_ratio=round(dd["HC"][0] / BM["d_HC"], 3), bonobo_ratio=round(dd["HB"][0] / BM["d_HB"], 3),
    age_uncal_Ma=3.42, age_gorilla_cal_Ma=round(unc / (dd["HG"][0] / BM["d_HG"]), 2), age_orangutan_cal_Ma=round(unc / (dd["HO"][0] / BM["d_HO"]), 2),
    age_chimp_cal_Ma=round(unc / (dd["HC"][0] / BM["d_HC"]), 2), age_bonobo_cal_Ma=round(unc / (dd["HB"][0] / BM["d_HB"]), 2),
    polarization_on_Z4_tract=P2, f_blk_found=round(g2["f_blk"], 3), n_diag=nd2)
json.dump(dict(rows=out, sanity=san, BM=BM, BSD=BSD, NBASE_B=NBASE_B), open(A + "scratch/analysis.json", "w"), indent=1, default=str)
print(json.dumps(san, indent=1, default=str)); print(BM, BSD, NBASE_B)
for o in out:
    print(o["id"][16:], o["age_uncal_Ma"], o["ratio_chimp"], o["ratio_bonobo"], o["ratio_gorilla"], o["ratio_orangutan"], "|", o["age_gorilla_cal_Ma"], o["age_orangutan_cal_Ma"], "| f", o["f_blk_found"], o["f_blk_afr_catalog"], "diag", o["n_diag_sites"], "pol", o["pol_n_pol"], "blkAnc", o["pol_blk_ancestral"], "ordAnc", o["pol_ord_ancestral"], "C", o["pol_blk_eq_C"], o["pol_ord_eq_C"], "G", o["pol_blk_eq_G"], o["pol_ord_eq_G"])
