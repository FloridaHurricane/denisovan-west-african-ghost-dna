#!/usr/bin/env python3
"""Ape check analysis for the 34 Denisovan-looking catalog stretches. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
A = "/workspace/ghost-dna/catalog/ape_check/"; G = "/workspace/ghost-dna/"
Y = G + "followup/stageY/"
rows = [r for r in csv.DictReader(open(G + "trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
t2 = {}
for l in open(G + "catalog/results/tier2_verified.jsonl"):
    j = json.loads(l); t2[(str(j["ch"]), int(j["pos0"]))] = j
mut = json.load(open(G + "catalog/followup2/results/mut_local_divergence.json"))
base = mut["baseline_windows"]
BM = {k: float(np.mean([b[k] for b in base if b[k] == b[k]])) for k in ("d_HC", "d_HG", "d_CG", "d_HO")}
# samples / African haplotypes
samples = json.load(open(A + "haps/samples.json")); ns = len(samples)
meta = {}
for l in list(open(Y + "haplotype_slices/hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t"); rec = (t[5], t[8]); meta[t[0]] = rec
    if "." in t[1]: meta[t[1].split(".", 1)[1]] = rec
ped = {}
for l in list(open(Y + "haplotype_slices/ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = (t[5], t[6])
afr_s = []
for s in samples:
    if s in meta: afr_s.append(meta[s][1] == "AFRICA")
    elif s in ped: afr_s.append(ped[s][1] == "AFR")
    else: afr_s.append(False)
afr_s = np.array(afr_s); afr_h = np.repeat(afr_s, 2)
print("samples", ns, "African samples", int(afr_s.sum()))
CODE = {"A": 65, "C": 67, "G": 71, "T": 84}
def div(z, x, y):
    ok = (z[x] > 0) & (z[y] > 0); n = int(ok.sum())
    return (float((z[x][ok] != z[y][ok]).sum()) / n if n else float("nan")), n
def anc_consensus(z):
    c, g, o = z["C"], z["G"], z["O"]
    anc = np.zeros(len(c), np.uint8)
    m = (c > 0) & ((c == g) | (c == o)); anc[m] = c[m]
    m = (anc == 0) & (g > 0) & (g == o); anc[m] = g[m]
    m = (anc == 0) & (c > 0) & (g == 0) & (o == 0); anc[m] = c[m]
    return anc
def clusters(nm, f_expect):
    z = np.load(A + "haps/%s.npz" % nm)
    H = np.unpackbits(z["H"], axis=1)[:, :2 * ns].astype(np.int8)[:, afr_h]
    ref = np.array([CODE.get(str(x), 0) for x in z["ref"]]); alt = np.array([CODE.get(str(x), 0) for x in z["alt"]])
    af = H.mean(1)
    priv = (af >= 0.025) & (af <= 0.975)
    P = H[priv].astype(np.float32)
    Pc = P - P.mean(1, keepdims=True)
    u = np.ones(Pc.shape[0], np.float32)
    for _ in range(30):
        v = Pc.T @ u; v /= max(np.linalg.norm(v), 1e-9)
        u = Pc @ v; u /= max(np.linalg.norm(u), 1e-9)
    if u.sum() < 0: u = -u
    core = u > 0.25 * u.max()
    if core.sum() < 10: core = np.ones(len(u), bool)
    score = P[core].mean(0)
    p99 = float(np.percentile(score, 99)); thr = max(0.35, 0.5 * p99)
    blk = score >= thr; ordi = score <= 0.15
    return dict(pos=z["pos"], ref=ref, alt=alt, H=H, blk=blk, ord=ordi, f_blk=float(blk.mean()), n_afr=H.shape[1])
out = []
for r in rows:
    nm = r["id"]; j = t2[(r["ch"], int(r["pos0"]))]
    z = dict(np.load(A + "epo/%s.npz" % nm))
    d = {p: div(z, *p) for p in ("HC", "HB", "HG", "HO", "CG")}
    c = clusters(nm, float(r["f_blk_afr"]))
    b38 = int(z["b38"]); idx = c["pos"] - b38
    ok = (idx >= 0) & (idx < len(z["H"]))
    anc = anc_consensus(z)
    Hb, Ho = c["H"][:, c["blk"]], c["H"][:, c["ord"]]
    pb = Hb.mean(1); po = Ho.mean(1)
    # diagnostic sites
    blk_alt = (pb >= 0.65) & (po <= 0.15); blk_ref = (pb <= 0.35) & (po >= 0.85)
    diag = blk_alt | blk_ref
    cons_blk = np.where(pb >= 0.5, c["alt"], c["ref"]); cons_ord = np.where(po >= 0.5, c["alt"], c["ref"])
    res = dict(id=nm, ch=r["ch"], pos0=int(r["pos0"]), pos1=int(r["pos1"]), b38=b38, e38=int(z["e38"]),
               d_blk_ord=float(r["d_blk_ord"]), f_blk_afr_catalog=float(r["f_blk_afr"]),
               hc_fac_catalog=j["hc_fac"], t_blk_ord_cal_catalog_Ma=j["t_blk_ord_cal_Ma"], call_joint=j["call_joint"])
    for p in d:
        res["d_" + p] = round(d[p][0], 5) if d[p][0] == d[p][0] else None; res["n_" + p] = d[p][1]
    uncal = float(r["d_blk_ord"]) * 0.10  # catalog raw clock: 0.10 Ma per (diff per 10 kb)
    res["age_uncal_Ma_rawclock"] = round(uncal, 2)
    res["age_chimp_cal_Ma_catalog"] = j["t_blk_ord_cal_Ma"]
    # catalog-style calibrated clock (same mutation-rate convention as the catalog's chimp calibration)
    for s, key in (("C", "HC"), ("G", "HG"), ("O", "HO"), ("B", "HB")):
        dv = res["d_" + key]
        if dv is None or res["n_" + key] < 3000: res["ratio_" + key] = None; continue
        bm = BM.get("d_" + key)
        res["ratio_" + key] = round(dv / bm, 3) if bm else None
    out.append((res, c, diag, cons_blk, cons_ord, anc, idx, ok, z))
json.dump(BM, open(A + "baseline_means.json", "w"))
import pickle
pickle.dump(out, open(A + "scratch/stage1.pkl", "wb"))
for res, c, diag, *_ in out:
    print(res["id"], res["d_HC"], res["d_HB"], res["d_HG"], res["d_HO"], "f_blk %.3f vs cat %.3f" % (c["f_blk"], res["f_blk_afr_catalog"]), "diag", int(diag.sum()), "nblk", int(c["blk"].sum()))
print(BM)
