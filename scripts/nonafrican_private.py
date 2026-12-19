#!/usr/bin/env python3
"""GD-78: non-African sharing using Africa-private diagnostic sites. The plain deep-vs-ordinary diagnostic rule of
denisovan_origin/analyze_step3_step4.py works for the 34 Denisovan-looking stretches, but at many 'neither' stretches a large
share of the deep-vs-ordinary marker letters are also common outside Africa, so it over-calls non-African carriers there.
Here a diagnostic site also has to carry the deep letter in <= 1% of EUR/EAS/SAS haplotypes (Africa-private), matching the
Africa-private marker logic of catalog/followup/check3b_neither_freq.py. UNTESTED HYPOTHESIS WORK."""
import sys, os, csv, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/catalog/mystery_134"); sys.path.insert(0, "/workspace/ghost-dna/catalog/ape_check")
import tractlib as T
from groups import define_groups
from fallback_groups import define_groups_fallback
O = "/workspace/ghost-dna/catalog/mystery_134/"; W = O + "scratch/windows/"; DO = "/workspace/ghost-dna/catalog/denisovan_origin/"
YS = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
samples = json.load(open(W + "samples.json")); ns = len(samples)
meta = {}
for l in list(open(YS + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t")
    for k in (t[0], t[1].split(".", 1)[1] if "." in t[1] else t[1]): meta[k] = ("HGDP", t[8], t[5])
ped = {}
for l in list(open(YS + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = (t[5], t[6])
lab = [meta[s] if s in meta else (("1KG", ped[s][1], ped[s][0]) if s in ped else ("?", "?", "?")) for s in samples]
hlab = [l for l in lab for _ in (0, 1)]
def grp(l):
    src, reg, pop = l
    if src == "HGDP": return {"OCEANIA": "OCN", "EAST_ASIA": "EAS", "CENTRAL_SOUTH_ASIA": "SAS", "EUROPE": "EUR", "MIDDLE_EAST": "MID", "AFRICA": "AFR", "AMERICA": "AMR"}.get(reg, "?")
    if src == "1KG":
        if pop in ("ACB", "ASW"): return "AFRADM"
        return {"AFR": "AFR", "EAS": "EAS", "SAS": "SAS", "EUR": "EUR", "AMR": "AMR"}.get(reg, "?")
    return "?"
G = np.array([grp(l) for l in hlab]); afr = G == "AFR"; ooa = np.isin(G, ["EUR", "EAS", "SAS"])
CODE = T.CODE
cat = list(csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t"))
tab = {r["id"]: r for r in csv.DictReader(open(O + "mystery_134_table.tsv"), delimiter="\t")}
out = []
for c in cat:
    if c["cat"] not in ("neither", "Denisovan-looking"): continue
    nm = c["id"]; b = int(c["b38"]); e = int(c["e38"])
    if c["cat"] == "neither":
        w = dict(np.load(W + "%s.npz" % nm)); Hall = np.unpackbits(w["H"], axis=1)[:, :2 * ns]
        core = (w["pos"] >= b) & (w["pos"] <= e)
        fexp = float(tab[nm]["catalog_f_blk_afr"])
        try: g = define_groups(Hall[:, afr][core].astype(np.int8), fexp)
        except Exception: g = define_groups_fallback(Hall[:, afr][core].astype(np.int8), fexp)
        ai = np.where(afr)[0]
        bf = np.zeros(Hall.shape[1], bool); bf[ai[g["blk"]]] = True
        of = np.zeros(Hall.shape[1], bool); of[ai[g["ord"]]] = True
    else:
        w = dict(np.load(DO + "windows/%s.npz" % nm)); Hall = np.unpackbits(w["H"], axis=1)[:, :2 * ns]
        cc = dict(np.load(DO + "scratch/step34/core_%s.npz" % nm)); bf = cc["blk_full"]; of = cc["ord_full"]
    pos = w["pos"]; core = (pos >= b) & (pos <= e)
    ref = np.array([CODE.get(str(x), 0) for x in w["ref"]]); alt = np.array([CODE.get(str(x), 0) for x in w["alt"]])
    AL = np.where(Hall == 1, alt[:, None], ref[:, None])
    pb = (AL[:, bf] == alt[:, None]).mean(1); po = (AL[:, of] == alt[:, None]).mean(1)
    diag = (((pb >= 0.65) & (po <= 0.15)) | ((pb <= 0.35) & (po >= 0.85))) & core
    blk_al = np.where(pb >= 0.5, alt, ref); ord_al = np.where(pb >= 0.5, ref, alt)
    fo = (AL == blk_al[:, None])[:, ooa].mean(1)
    priv = diag & (fo <= 0.01)
    r = dict(id=nm, cat=c["cat"], n_diag=int(diag.sum()), n_diag_africa_private=int(priv.sum()),
             frac_diag_africa_private=round(float(priv.sum() / max(1, diag.sum())), 3))
    for tag, dd in (("plain", diag), ("private", priv)):
        if dd.sum() < 5:
            for gg in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID", "AFRADM"): r["%s_carriers_%s" % (tag, gg)] = ""
            r[tag + "_recover"] = ""; continue
        A_ = AL[dd]
        mbh = (A_ == blk_al[dd][:, None]).mean(0); moh = (A_ == ord_al[dd][:, None]).mean(0)
        car = (mbh >= 0.7) & (mbh > moh)
        r[tag + "_recover"] = round(float(car[bf].mean()), 3)
        for gg in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID", "AFRADM"):
            mm = G == gg
            if gg == "MID": mm = mm & ~(np.array([l[2] for l in hlab]) == "Mozabite")
            r["%s_carriers_%s" % (tag, gg)] = int((car & mm).sum())
    out.append(r)
with open(O + "scratch/nonafrican_private_diag.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); wr.writeheader(); wr.writerows(out)
for r in out:
    if r["cat"] == "neither" or True:
        print(r["cat"][:7], r["id"][16:] if r["id"] != "CTRL_MUC7" else r["id"], "diag", r["n_diag"], "priv", r["n_diag_africa_private"],
              "| plain EUR/EAS/SAS", r["plain_carriers_EUR"], r["plain_carriers_EAS"], r["plain_carriers_SAS"],
              "| private EUR/EAS/SAS/AMR/OCN", r["private_carriers_EUR"], r["private_carriers_EAS"], r["private_carriers_SAS"], r["private_carriers_AMR"], r["private_carriers_OCN"], "rec", r["private_recover"])
