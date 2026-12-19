#!/usr/bin/env python3
"""GD-63 Test #3 (Neanderthals Vindija 33.19, Altai, Chagyrskaya 8 + ancient South African Ballito Bay A + modern African subgroups)
and Test #4 (Northern vs Southern Denisovan: African deep copy in living Oceanians, East/South Asians, Europeans, Middle Easterners).
All on the core windows of the 34 Denisovan-looking African stretches, at the Test #1 diagnostic sites. UNTESTED HYPOTHESIS WORK. Single-threaded."""
import numpy as np, csv, json, collections
O = "/workspace/ghost-dna/catalog/denisovan_origin/"; SC = O + "scratch/step34/"
prev = {r["id"]: r for r in csv.DictReader(open(O + "denisovan_origin_34.tsv"), delimiter="\t")}
tr = {r["id"]: r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/results/catalog203_trace_overlap.tsv"), delimiter="\t")}
lab = json.load(open(SC + "sample_labels.json")); hlab = [l for l in lab for _ in (0, 1)]
NH = len(hlab)
def grp(l):
    src, reg, pop, lt = l
    if src == "HGDP":
        return {"OCEANIA": "OCN", "EAST_ASIA": "EAS", "CENTRAL_SOUTH_ASIA": "SAS", "EUROPE": "EUR", "MIDDLE_EAST": "MID", "AFRICA": "AFR", "AMERICA": "AMR"}.get(reg, "?")
    if src == "1KG":
        if pop in ("ACB", "ASW"): return "AFRADM"
        return {"AFR": "AFR", "EAS": "EAS", "SAS": "SAS", "EUR": "EUR", "AMR": "AMR"}.get(reg, "?")
    return "?"
G = np.array([grp(l) for l in hlab]); POP = np.array([l[2] for l in hlab])
BC = {65: 0, 67: 1, 71: 2, 84: 3}
SUBS = ["YRI", "ESN", "GWD", "MSL", "LWK"]
HG = ["San", "Mbuti", "Biaka"]

def dip_fracs(gt, blk, orda, mask):
    ok = mask & (gt[:, 0] > 0) & (gt[:, 1] > 0)
    if ok.sum() == 0: return np.nan, np.nan, 0, np.nan
    mb = ((gt[ok, 0] == blk[ok]).astype(float) + (gt[ok, 1] == blk[ok])) / 2
    mo = ((gt[ok, 0] == orda[ok]).astype(float) + (gt[ok, 1] == orda[ok])) / 2
    het = float((gt[ok, 0] != gt[ok, 1]).mean())
    return float(mb.mean()), float(mo.mean()), int(ok.sum()), het

def read_fracs(cnt, blk, orda, mask, dep_min=4):
    c = cnt.astype(float); dep = c.sum(1); ok = mask & (dep >= dep_min)
    if ok.sum() == 0: return np.nan, np.nan, 0, 0
    fb = np.array([c[i, BC[b]] if b in BC else 0 for i, b in enumerate(blk)])
    fo = np.array([c[i, BC[b]] if b in BC else 0 for i, b in enumerate(orda)])
    return float(fb[ok].sum() / dep[ok].sum()), float(fo[ok].sum() / dep[ok].sum()), int(ok.sum()), float(np.median(dep[ok]))

def nea_status(mb):
    if not np.isfinite(mb): return "not readable"
    if mb >= 0.65: return "present"
    if mb >= 0.35: return "partial"
    return "absent"

rows = []
for nm in prev:
    z = dict(np.load(SC + "core_%s.npz" % nm)); p = prev[nm]
    d = z["diag"]; blk = z["blk_al"]; orda = z["ord_al"]
    tv = np.array([(a in (65, 71)) != (b in (65, 71)) for a, b in zip(blk, orda)])
    r = dict(id=nm, stretch=nm[16:], is_chr10_blockD=p["is_chr10_blockD"], step1_clue=p["step1_clue"],
             test1_path1_clue=p["step1_clue"].startswith("Path 1"), n_diag_sites=int(d.sum()), n_diag_tv_sites=int((d & tv).sum()))
    # ---- archaic diploid calls
    for k, tag in (("den", "den"), ("vin", "vin"), ("altnea", "altnea")):
        mb, mo, n, het = dip_fracs(z[k], blk, orda, d)
        r[tag + "_match_blk"] = round(mb, 3); r[tag + "_match_ord"] = round(mo, 3); r[tag + "_n_diag_called"] = n
        r[tag + "_d_blk_per_site"] = round(1 - mb, 3); r[tag + "_d_ord_per_site"] = round(1 - mo, 3)
        r[tag + "_het_frac_diag"] = round(het, 3)
        mbt, mot, nt, _ = dip_fracs(z[k], blk, orda, d & tv)
        r[tag + "_match_blk_tv"] = round(mbt, 3) if np.isfinite(mbt) else ""
    # ---- Chagyrskaya from reads
    fb, fo, n, dep = read_fracs(z["chag_cnt"], blk, orda, d)
    r["chag_match_blk"] = round(fb, 3); r["chag_match_ord"] = round(fo, 3); r["chag_n_diag_called"] = n; r["chag_median_depth"] = dep
    r["chag_d_blk_per_site"] = round(1 - fb, 3); r["chag_d_ord_per_site"] = round(1 - fo, 3)
    fbt, _, _, _ = read_fracs(z["chag_cnt"], blk, orda, d & tv); r["chag_match_blk_tv"] = round(fbt, 3)
    for tag in ("den", "vin", "altnea", "chag"):
        r[tag + "_status"] = nea_status(r[tag + "_match_blk"])
    sts = [r[t + "_status"] for t in ("vin", "altnea", "chag")]
    r["n_neanderthals_present"] = sts.count("present"); r["n_neanderthals_partial"] = sts.count("partial")
    r["neanderthal_summary"] = ("present in %d of 3" % sts.count("present")) if "present" in sts else (("partial in %d of 3" % sts.count("partial")) if "partial" in sts else "absent in all 3")
    # ---- Ballito Bay A (reads)
    fb, fo, n, dep = read_fracs(z["ballito_cnt"], blk, orda, d)
    fbt, fot, nt, _ = read_fracs(z["ballito_cnt"], blk, orda, d & tv)
    r["ballito_blk_read_frac"] = round(fb, 3); r["ballito_ord_read_frac"] = round(fo, 3); r["ballito_n_diag_sites"] = n; r["ballito_median_depth"] = dep
    r["ballito_blk_read_frac_tv"] = round(fbt, 3) if np.isfinite(fbt) else ""; r["ballito_n_tv_sites"] = nt
    use = fbt if np.isfinite(fbt) else fb
    r["ballito_status"] = "present (reads carry the deep-copy letters)" if use >= 0.35 else ("partly present / unclear" if use >= 0.15 else "not seen in this one person")
    # ---- modern haplotypes
    H = np.unpackbits(z["Hall"], axis=1)[:, :NH][d]
    A_ = np.where(H == 1, z["alt"][d][:, None], z["ref"][d][:, None])
    mbh = (A_ == blk[d][:, None]).mean(0); moh = (A_ == orda[d][:, None]).mean(0)
    car = (mbh >= 0.7) & (mbh > moh)
    afr = z["afr_h"]; blkg = z["blk_full"]
    r["blk_haps_recovered_by_carrier_rule"] = round(float(car[blkg].mean()), 3)
    for s in SUBS + HG:
        m = (POP == s) & afr
        r["freq_deep_%s" % s] = round(float(blkg[m].mean()), 3) if m.sum() else ""
        r["n_haps_%s" % s] = int(m.sum())
    r["freq_deep_all_african"] = round(float(blkg[afr].mean()), 3)
    r["n_african_subgroups_with_deep_copy"] = sum(1 for s in SUBS + HG if (POP == s).any() and blkg[(POP == s) & afr].mean() > 0)
    den = z["den"][d]; okd = den[:, 0] > 0
    def hden(h):
        return float((((den[okd, 0] == A_[okd, h]).astype(float) + (den[okd, 1] == A_[okd, h])) / 2).mean())
    moz = POP == "Mozabite"
    r["carriers_Mozabite_NAfrica"] = int((car & moz).sum()); r["n_haps_Mozabite_NAfrica"] = int(moz.sum())
    for gname in ("OCN", "EAS", "SAS", "EUR", "MID", "AMR", "AFRADM"):
        m = (G == gname) & ~moz; idx = np.where(car & m)[0]
        r["carriers_%s" % gname] = int(len(idx)); r["n_haps_%s" % gname] = int(m.sum())
        r["carrier_freq_%s" % gname] = round(len(idx) / max(int(m.sum()), 1), 4)
        if gname in ("OCN", "EAS", "SAS"):
            r["carriers_%s_match_to_altai_den" % gname] = round(float(np.mean([hden(h) for h in idx])), 3) if len(idx) else ""
            r["carriers_%s_match_to_afr_deep" % gname] = round(float(np.mean([mbh[h] for h in idx])), 3) if len(idx) else ""
            r["carrier_pops_%s" % gname] = ";".join("%s:%d" % kv for kv in sorted(collections.Counter(POP[idx]).items()))
    t = tr[nm]
    for gname in ("ocn", "eas", "sas", "eur"):
        r["trace_%s_DEN_haps" % gname] = t["%s_DEN_haps_cov50" % gname]
    # classification for Test 4 (a group counts as carrying the deep copy if >= 2 haplotypes carry it)
    den_present = r["den_match_blk"] >= 0.65
    ocn_car = r["carriers_OCN"]; asia_car = r["carriers_EAS"] + r["carriers_SAS"]
    if not den_present:
        cls = "Altai Denisovan itself matches the deep copy only weakly here"
    elif ocn_car >= 2:
        cls = "Northern + Southern compatible: deep copy in Altai Denisovan, Oceanians and Africans"
    elif asia_car >= 2:
        cls = "Deep copy in Altai Denisovan and East/South Asians, not Oceanians"
    else:
        cls = "Altai-only: deep copy in Altai Denisovan + Africans, not seen in Oceanians or East/South Asians"
    if max(r["carrier_freq_EUR"], r["carrier_freq_EAS"], r["carrier_freq_SAS"]) >= 0.05:
        cls += "; NOTE: deep copy is also common (>=5%) in Europeans/Asians, so it is a widespread old variant"
    if ocn_car == 1 or asia_car == 1:
        cls += "; one lone carrier outside Africa ignored"
    r["test4_class"] = cls
    rows.append(r)

cols = list(rows[0].keys())
with open(O + "denisovan_origin_step3_step4.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows: f.write("\t".join(str(r[c]) for c in cols) + "\n")
json.dump(rows, open(SC + "step34_rows.json", "w"), default=str)
for r in rows:
    print(r["stretch"], "P1" if r["test1_path1_clue"] else "  ", "D" if r["is_chr10_blockD"] == "True" else " ", "den", r["den_match_blk"], "| vin", r["vin_match_blk"], "alt", r["altnea_match_blk"], "chg", r["chag_match_blk"], r["neanderthal_summary"],
          "| ball", r["ballito_blk_read_frac"], r["ballito_blk_read_frac_tv"], "| OCN", r["carriers_OCN"], "EAS", r["carriers_EAS"], "SAS", r["carriers_SAS"], "EUR", r["carriers_EUR"], "MID", r["carriers_MID"], "|", r["test4_class"][:60])
