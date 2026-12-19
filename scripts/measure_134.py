#!/usr/bin/env python3
"""GD-78: unbroken lengths (primary per-SNP method of traits_and_two_waves/partB_two_waves.py), genetic lengths and length ages
for the 134 verified 'neither' stretches; plus deep-copy carrier frequencies by population (carrier rule of
denisovan_origin/analyze_step3_step4.py). Also recomputes the same population frequencies for the 34 Denisovan-looking stretches
from the cached windows. UNTESTED HYPOTHESIS WORK."""
import sys, os, csv, json, numpy as np
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, "/workspace/ghost-dna/catalog/mystery_134"); sys.path.insert(0, "/workspace/ghost-dna/catalog/ape_check")
import tractlib as T
from groups import define_groups
from fallback_groups import define_groups_fallback
O = "/workspace/ghost-dna/catalog/mystery_134/"; W = O + "scratch/windows/"; DO = "/workspace/ghost-dna/catalog/denisovan_origin/"
YS = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
cat = list(csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t"))
T2 = {}
for f in ("/workspace/ghost-dna/catalog/followup/results/check3_neither_tier2.jsonl", "/workspace/ghost-dna/catalog/results/tier2_verified.jsonl"):
    for l in open(f):
        x = json.loads(l); T2.setdefault(x["id"], x)
samples = json.load(open(W + "samples.json")); ns = len(samples)
assert samples == json.load(open(DO + "windows/samples.json"))
meta = {}
for l in list(open(YS + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t")
    for k in (t[0], t[1].split(".", 1)[1] if "." in t[1] else t[1]): meta[k] = ("HGDP", t[8], t[5])
ped = {}
for l in list(open(YS + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = (t[5], t[6])
lab = []
for s in samples:
    if s in meta: lab.append(meta[s])
    elif s in ped: lab.append(("1KG", ped[s][1], ped[s][0]))
    else: lab.append(("?", "?", "?"))
hlab = [l for l in lab for _ in (0, 1)]
def grp(l):
    src, reg, pop = l
    if src == "HGDP":
        return {"OCEANIA": "OCN", "EAST_ASIA": "EAS", "CENTRAL_SOUTH_ASIA": "SAS", "EUROPE": "EUR", "MIDDLE_EAST": "MID", "AFRICA": "AFR", "AMERICA": "AMR"}.get(reg, "?")
    if src == "1KG":
        if pop in ("ACB", "ASW"): return "AFRADM"
        return {"AFR": "AFR", "EAS": "EAS", "SAS": "SAS", "EUR": "EUR", "AMR": "AMR"}.get(reg, "?")
    return "?"
G = np.array([grp(l) for l in hlab]); POP = np.array([l[2] for l in hlab]); SRC = np.array([l[0] for l in hlab])
afr_h = G == "AFR"
CODE = T.CODE
SUBS = ["YRI", "ESN", "GWD", "MSL", "LWK"]; HG = ["San", "Mbuti", "Biaka"]

def carriers(pos, ref, alt, Hall, bf, of, b, e, diag_override=None):
    core = (pos >= b) & (pos <= e)
    refc = np.array([CODE.get(str(x), 0) for x in ref]); altc = np.array([CODE.get(str(x), 0) for x in alt])
    ALc = np.where(Hall == 1, altc[:, None], refc[:, None])
    pb = (ALc[:, bf] == altc[:, None]).mean(1); po = (ALc[:, of] == altc[:, None]).mean(1)
    diag = (((pb >= 0.65) & (po <= 0.15)) | ((pb <= 0.35) & (po >= 0.85))) & core
    if diag_override is not None: diag = diag_override
    blk_al = np.where(pb >= 0.5, altc, refc); ord_al = np.where(pb >= 0.5, refc, altc)
    A_ = ALc[diag]
    mbh = (A_ == blk_al[diag][:, None]).mean(0); moh = (A_ == ord_al[diag][:, None]).mean(0)
    car = (mbh >= 0.7) & (mbh > moh)
    return car, int(diag.sum())

def popfreq(car, bf, of):
    r = {}
    r["carrier_rule_recovers_deep_haps"] = round(float(car[bf].mean()), 3) if bf.sum() else None
    r["carrier_rule_false_on_ordinary"] = round(float(car[of].mean()), 3) if of.sum() else None
    for s in SUBS:
        m = (POP == s) & (SRC == "1KG")
        r["freq_deep_%s" % s] = round(float(bf[m].mean()), 4); r["n_haps_%s" % s] = int(m.sum())
        r["carrierfreq_%s" % s] = round(float(car[m].mean()), 4)
    for s in HG:
        m = (POP == s) & (SRC == "HGDP")
        r["freq_deep_%s" % s] = round(float(bf[m].mean()), 4); r["n_haps_%s" % s] = int(m.sum())
        r["carrierfreq_%s" % s] = round(float(car[m].mean()), 4)
    r["freq_deep_all_african"] = round(float(bf[afr_h].mean()), 4)
    r["n_1KG_AFR_subpops_with_deep_copy"] = sum(1 for s in SUBS if r["freq_deep_%s" % s] > 0)
    r["n_hunter_gatherer_groups_with_deep_copy"] = sum(1 for s in HG if r["freq_deep_%s" % s] > 0)
    r["n_hunter_gatherer_groups_with_carrier"] = sum(1 for s in HG if r["carrierfreq_%s" % s] > 0)
    moz = POP == "Mozabite"
    r["carriers_Mozabite"] = int((car & moz).sum()); r["n_haps_Mozabite"] = int(moz.sum())
    for g in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID", "AFRADM"):
        m = (G == g) & ~(moz if g == "MID" else False)
        r["carriers_%s" % g] = int((car & m).sum()); r["n_haps_%s" % g] = int(m.sum())
        r["carrier_freq_%s" % g] = round(float(car[m].mean()), 4) if m.sum() else None
    nonafr_1kg = np.isin(G, ["EUR", "EAS", "SAS", "AMR"])
    r["carriers_1KG_nonAFR_EUR_EAS_SAS_AMR"] = int((car & nonafr_1kg).sum()); r["n_haps_1KG_nonAFR"] = int(nonafr_1kg.sum())
    r["carrier_freq_1KG_nonAFR"] = round(float(car[nonafr_1kg].mean()), 5)
    return r

rows134 = []; rows34 = []; probs = []
for c in cat:
    nm = c["id"]; ch = c["ch"]; b = int(c["b38"]); e = int(c["e38"])
    if c["cat"] == "neither":
        fn = W + "%s.npz" % nm
        if not os.path.exists(fn): probs.append((nm, "window missing")); continue
        w = dict(np.load(fn)); Hall = np.unpackbits(w["H"], axis=1)[:, :2 * ns]
        core = (w["pos"] >= b) & (w["pos"] <= e)
        Ha = Hall[:, afr_h].astype(np.int8)
        fexp = float(T2[nm]["f_blk_afr"])
        gnote = "PCA block (ape-check define_groups)"
        try: g = define_groups(Ha[core], fexp)
        except Exception as ex:
            g = define_groups_fallback(Ha[core], fexp); gnote = "fallback PCA grouping (define_groups found no candidate)"; probs.append((nm, "used fallback grouping"))
        ai = np.where(afr_h)[0]
        bf = np.zeros(Hall.shape[1], bool); bf[ai[g["blk"]]] = True
        of = np.zeros(Hall.shape[1], bool); of[ai[g["ord"]]] = True
        res = T.tract(w["pos"], w["ref"], w["alt"], Hall, bf, of, b, e)
        if res is None: probs.append((nm, "no marker cluster overlaps core")); continue
        rec, mid = res
        rec = T.add_maps(rec, ch, rec["tract_start_hg38"], rec["tract_end_hg38"], mid)
        car, nd = carriers(w["pos"], w["ref"], w["alt"], Hall, bf, of, b, e)
        t2 = T2[nm]
        base = dict(id=nm, chrom="chr" + ch, hg19_core_start=int(c["pos0"]), hg38_core_start=b, hg38_core_end=e, core_kb=int(c["pos1"]) - int(c["pos0"]),
                    genes=t2.get("genes") or "intergenic", catalog_f_blk_afr=fexp, group_f_blk_found=round(g["f_blk"], 4), group_freq_err=round(g["freq_err"], 4),
                    depth_d_blk_ord_per10kb=t2["d_blk_ord"], depth_age_chimpcal_Ma=t2["t_blk_ord_cal_Ma"], hc_fac=t2.get("hc_fac"),
                    der_den_only=t2.get("der_den_only"), der_nea_only=t2.get("der_nea_only"), der_both=t2.get("der_both"), der_afr_only=t2.get("der_afr_only"),
                    recomb_cM_Mb_catalog=t2.get("recomb_cM_Mb"), group_method=gnote, n_diag_sites_carrier_rule=nd)
        base.update(rec); base.update(popfreq(car, bf, of)); rows134.append(base)
    elif c["cat"] == "Denisovan-looking":
        w = dict(np.load(DO + "windows/%s.npz" % nm)); cc = dict(np.load(DO + "scratch/step34/core_%s.npz" % nm))
        Hall = np.unpackbits(w["H"], axis=1)[:, :2 * ns]
        bf = cc["blk_full"]; of = cc["ord_full"]
        car, nd = carriers(w["pos"], w["ref"], w["alt"], Hall, bf, of, b, e)
        car2, nd2 = carriers(w["pos"], w["ref"], w["alt"], Hall, bf, of, b, e)
        r = dict(id=nm); r.update(popfreq(car, bf, of)); r["n_diag_sites_carrier_rule"] = nd
        p2 = popfreq(car2, bf, of)
        for k, v in p2.items(): r["unpol_" + k] = v
        r["unpol_n_diag_sites_carrier_rule"] = nd2
        rows34.append(r)
for fn, rows in ((O + "scratch/lengths_geo_134.tsv", rows134), (O + "scratch/geo_34_recomputed.tsv", rows34)):
    with open(fn, "w") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t"); wr.writeheader(); wr.writerows(rows)
print("134 done", len(rows134), "34 done", len(rows34), "problems", probs)
