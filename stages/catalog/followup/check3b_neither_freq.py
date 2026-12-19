#!/usr/bin/env python3
"""Check 3b: for the Tier-2 verified 'neither/ghost' stretches, measure how common the stretch is in each
African group (1000 Genomes AFR subpopulations + HGDP African groups incl. San, Mbuti, Biaka), compute Tajima's D
in Africans, and test enrichment near immune / mucin / olfactory genes.
Data: gnomAD HGDP+1KG phased haplotypes v2 (GRCh38), region slices only. UNTESTED HYPOTHESIS WORK."""
import os, sys, json, gzip, collections
import numpy as np, pysam
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import bcfrange as BR
FU = "/workspace/ghost-dna/catalog/followup/"; SC = FU + "scratch/"; GN_SC = SC + "gn/"; RES = FU + "results/"
L.LOG = FU + "bytes_followup.log"; L.LIMIT = 1_960_000_000
os.makedirs(GN_SC, exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
GN = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
YSL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"

def hdr(ch):
    for hf in (SC + "idx/hdr%s.bin" % ch, "/workspace/ghost-dna/followup/stageY/scratch/idx/hdr%s.bin" % ch):
        if os.path.exists(hf) and os.path.getsize(hf) > 0: break
    else:
        hf = SC + "idx/hdr%s.bin" % ch
        open(hf, "wb").write(BR.header(GN % ch, "gnomad_hdr" + ch))
    h = open(hf, "rb").read(); t = h[9:].split(b"\x00")[0].decode()
    names = [l[13:].split(",")[0].rstrip(">") for l in t.split("\n") if l.startswith("##contig=<ID=")]
    return h, names.index("chr" + ch)
def csi(ch):
    for fn in (SC + "idx/gn%s.csi" % ch, "/workspace/ghost-dna/followup/stageY/scratch/idx/gn%s.csi" % ch):
        if os.path.exists(fn): break
    else:
        open(fn, "wb").write(L.http(GN % ch + ".csi", tag="gnomad_csi" + ch))
    d = open(fn, "rb").read()
    if d[:2] == b"\x1f\x8b": d = gzip.decompress(d)
    return BR.parse_csi(d)

def load_slice(name, ch, b38, e38):
    fn = GN_SC + name + ".npz"
    if os.path.exists(fn): return dict(np.load(fn, allow_pickle=True))
    h, rid = hdr(ch); ix = csi(ch); tmp = GN_SC + "tmp_%s.bcf" % name
    BR.fetch(GN % ch, ix, rid, b38, e38, h, tmp, "gnomad3b_" + name)
    vf = pysam.VariantFile(tmp); samples = list(vf.header.samples); ns = len(samples)
    pos = []; ref = []; alt = []; H = []
    for rec in vf:
        if rec.pos < b38 or rec.pos > e38 or len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        hh = np.array([s["GT"] for s in rec.samples.values()], dtype=np.int16)
        if hh.shape != (ns, 2): continue
        hh = np.where(hh < 0, 0, hh)
        if hh.max() > 1: continue
        pos.append(rec.pos); ref.append(rec.ref); alt.append(rec.alts[0]); H.append(np.packbits(hh.reshape(-1).astype(np.uint8)))
    vf.close(); os.remove(tmp)
    out = dict(pos=np.array(pos, np.int64), ref=np.array(ref), alt=np.array(alt), H=np.array(H, np.uint8), samples=np.array(samples))
    np.savez_compressed(fn, **out); return out

# sample labels
meta = {}; lib = {}
for l in list(open(YSL + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t"); rec = (t[5], t[8]); meta[t[0]] = rec
    if "." in t[1]: meta[t[1].split(".", 1)[1]] = rec
ped = {}
for l in list(open(YSL + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = (t[5], t[6])
kg2504 = set(np.load("/workspace/ghost-dna/followup/stageV/results/D_haps.npz", allow_pickle=True)["samples"].tolist())
def labels(samples):
    info = []
    for s in samples:
        if s in meta: info.append(("HGDP",) + meta[s])
        elif s in ped and s in kg2504: info.append(("1KG",) + ped[s])
        else: info.append(("other", "NA", "NA"))
    return [x for i in info for x in (i, i)]

def tajd(M):
    n = M.shape[1]
    if n < 4 or M.shape[0] == 0: return np.nan, 0
    ac = M.sum(1); keep = (ac > 0) & (ac < n); M = M[keep]; ac = ac[keep]; S = len(ac)
    if S < 2: return np.nan, S
    pi = float((2 * ac * (n - ac) / (n * (n - 1))).sum())
    a1 = sum(1.0 / i for i in range(1, n)); a2 = sum(1.0 / i ** 2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1)); b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1; c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1 = c1 / a1; e2 = c2 / (a1 ** 2 + a2)
    return float((pi - S / a1) / np.sqrt(e1 * S + e2 * S * (S - 1))), S

def analyse(lo):
    ch = lo["ch"]; b38 = int(lo["b38"]); e38 = int(lo["e38"]); pad = 15000
    z = load_slice(lo["id"], ch, b38 - pad, e38 + pad)
    pos = z["pos"]; H = np.unpackbits(z["H"], axis=1)[:, : z["H"].shape[1] * 8]
    ns = len(z["samples"]); H = H[:, : 2 * ns].astype(np.int8)
    lab = labels(list(z["samples"]))
    ds = np.array([x[0] for x in lab]); pop = np.array([x[1] for x in lab]); reg = np.array([x[2] for x in lab])
    afr = ((ds == "1KG") & (reg == "AFR")) | ((ds == "HGDP") & (reg == "AFRICA"))
    ooa = ((ds == "1KG") & np.isin(reg, ["EUR", "EAS", "SAS"])) | ((ds == "HGDP") & np.isin(reg, ["EUROPE", "EAST_ASIA", "CENTRAL_SOUTH_ASIA"]))
    inloc = (pos >= b38) & (pos <= e38)
    Hl = H[inloc]; A = Hl[:, afr]
    fa = A.mean(1); fo = Hl[:, ooa].mean(1)
    d1 = (fa >= 0.025) & (fo <= 0.01); d2 = (fa <= 0.975) & (fo >= 0.99)
    idx = np.where(d1 | d2)[0]
    res = {"id": lo["id"], "ch": ch, "pos0": lo["pos0"], "b38": b38, "e38": e38, "genes": lo.get("genes"), "verdict": lo["verdict"],
           "t_blk_ord_cal_Ma": lo.get("t_blk_ord_cal_Ma"), "n_priv": int(len(idx)), "n_afr_haps": int(afr.sum())}
    if len(idx) < 10:
        res["status"] = "too_few_private"; return res
    P = A[idx].astype(np.float32).copy(); P[d2[idx]] = 1 - P[d2[idx]]
    Pc = P - P.mean(1, keepdims=True); u = np.ones(len(idx), np.float32)
    for _ in range(12):
        v = Pc.T @ u; nv = np.linalg.norm(v)
        if nv < 1e-8: break
        u = Pc @ v; nu = np.linalg.norm(u)
        if nu < 1e-8: break
        u /= nu
    if u.sum() < 0: u = -u
    core = u > 0.25 * u.max()
    if core.sum() < 10: core = np.ones(len(idx), bool)
    sa = P[core].mean(0)
    thr = max(0.35, 0.5 * float(np.percentile(sa, 99)))
    blk_a = sa >= thr; ord_a = sa <= 0.15
    Pall = Hl[idx].astype(np.float32).copy(); Pall[d2[idx]] = 1 - Pall[d2[idx]]
    sall = Pall[core].mean(0)
    blk = sall >= thr
    pb = A[:, blk_a].mean(1); po = A[:, ord_a].mean(1)
    diag = ((pb >= 0.8) & (po <= 0.2)) | ((pb <= 0.2) & (po >= 0.8))
    res.update({"n_blk_afr": int(blk_a.sum()), "f_blk_afr": round(float(blk_a.mean()), 4), "n_diag": int(diag.sum()),
                "f_blk_ooa": round(float(blk[ooa].mean()), 4)})
    groups = {}
    for p in ["YRI", "ESN", "GWD", "MSL", "LWK", "ASW", "ACB"]:
        m = (ds == "1KG") & (pop == p); groups["1KG_" + p] = m
    for p in ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba", "BantuKenya", "BantuSouthAfrica"]:
        m = (ds == "HGDP") & (pop == p); groups["HGDP_" + p] = m
    groups["AFR_all"] = afr; groups["OOA"] = ooa
    fr = {}
    for g, m in groups.items():
        fr[g] = [int((blk & m).sum()), int(m.sum()), round(float(blk[m].mean()), 4) if m.sum() else None]
    res["freq"] = fr
    # regional restriction: among African groups with >= 10 haplotypes, is the stretch mostly in one group?
    afrg = [g for g in fr if g not in ("AFR_all", "OOA") and fr[g][1] >= 10]
    tot = sum(fr[g][0] for g in afrg)
    shares = {g: fr[g][0] / tot for g in afrg} if tot else {}
    res["n_afr_groups_with_carriers"] = sum(1 for g in afrg if fr[g][0] > 0)
    res["n_afr_groups"] = len(afrg)
    res["max_group_share_of_carriers"] = round(max(shares.values()), 3) if shares else None
    hunt = ["HGDP_San", "HGDP_Mbuti", "HGDP_Biaka"]
    res["hunter_gatherer_freq"] = {g: fr[g][2] for g in hunt}
    # Tajima's D: locus and flanks
    Td = {}
    for nm, m in (("locus", inloc), ("left_flank", pos < b38), ("right_flank", pos > e38)):
        dA, SA = tajd(H[m][:, afr]); dN, SN = tajd(H[m][:, ooa])
        dn, _ = tajd(H[m][:, afr][:, ~blk_a])
        Td[nm] = {"AFR": None if np.isnan(dA) else round(dA, 3), "AFR_noncarriers": None if np.isnan(dn) else round(dn, 3),
                  "OOA": None if np.isnan(dN) else round(dN, 3), "S_AFR": SA}
    res["tajimaD"] = Td
    res["status"] = "ok"
    return res

if __name__ == "__main__":
    R = [json.loads(l) for l in open(RES + "check3_neither_tier2.jsonl")]
    V = [r for r in R if r["verdict"] == "Verified-Deep-Ghost"]
    old = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier2_verified.jsonl")]
    for r in old:
        if r.get("verdict") == "Verified-Deep-Ghost" and r["id"] not in {v["id"] for v in V}: V.append(r)
    lim = int(sys.argv[1]) if len(sys.argv) > 1 else len(V)
    print("verified neither loci", len(V), flush=True)
    out = []
    outfn = RES + ("check3b_neither_freq.jsonl" if lim >= len(V) else "check3b_pilot.jsonl")
    with open(outfn, "w") as fo:
        for i, lo in enumerate(V[:lim]):
            try: r = analyse(lo)
            except L.BudgetStop as e:
                print("BUDGET STOP", e, flush=True); break
            except Exception as e:
                r = {"id": lo["id"], "status": "error", "err": repr(e)[:300]}
            out.append(r); fo.write(json.dumps(r) + "\n"); fo.flush()
            print(i + 1, lo["id"], r.get("status"), r.get("f_blk_afr"), "bytes %.1f MB" % (L.used() / 1e6), flush=True)
