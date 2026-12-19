#!/usr/bin/env python3
"""GD-77 step 3: score ancient African skeletons across the 34 Denisovan-looking stretches at the diagnostic sites.
Deep-copy letter share = reads carrying the deep-copy letter / reads carrying either the deep-copy or the ordinary letter.
Damage-safe = transversion diagnostic sites only (ancient-DNA C->T / G->A damage cannot create those changes).
Calls (damage-safe share used when >= 5 transversion sites are covered, otherwise all sites, flagged):
  Present (high-confidence)  share >= 0.80 (deep copy on both copies)
  Partial/Heterozygous       0.25 <= share < 0.80 (deep copy on one copy)
  Absent (ordinary)          share < 0.25
  Too low coverage           < 5 covered diagnostic sites
UNTESTED HYPOTHESIS WORK."""
import csv, collections, os, numpy as np
O = os.path.dirname(os.path.abspath(__file__)) + "/"
CD = O + "scratch/counts/"
panel = collections.defaultdict(list)
for r in csv.DictReader(open(O + "diagnostic_panel_34.tsv"), delimiter="\t"):
    panel[r["stretch"]].append(r)
samples = list(csv.DictReader(open(O + "samples_scored.tsv"), delimiter="\t"))
PAPUAN = {"34kb_afr08_ge65_chr3_22870000", "34kb_afr10_ge50_chr3_143410000", "34kb_afr10_ge50_chr6_94378000",
          "34kb_afr10_ge50_chr6_127044000", "34kb_afr10_ge50_chr8_101694000", "20kb_afr10_ge42_chr13_105866000",
          "34kb_afr10_ge50_chr14_41646000"}  # >= 2 Oceanian carrier haplotypes in ../denisovan_origin step 4

def order_key(nm):
    c, p = nm.split("_chr")[1].split("_"); return (int(c), int(p))
stretches = sorted(panel, key=order_key)

def call(n_cov, share):
    if n_cov < 5: return "Too low coverage"
    if share >= 0.80: return "Present (high-confidence)"
    if share >= 0.25: return "Partial/Heterozygous"
    return "Absent (ordinary)"

rows = []
for smp in samples:
    sid = smp["id"]
    for k, nm in enumerate(stretches, 1):
        fn = CD + "%s__%s.npz" % (sid, nm)
        if not os.path.exists(fn): continue
        z = np.load(fn); P = z["pos19"]; cnt = z["cnt"]
        sites = sorted(panel[nm], key=lambda s: int(s["hg19_pos"]))
        assert [int(s["hg19_pos"]) for s in sites] == list(P), (sid, nm)
        deep = np.zeros(len(P), int); ordr = np.zeros(len(P), int); tv = np.zeros(len(P), bool)
        for i, s in enumerate(sites):
            deep[i] = cnt[i, "ACGT".index(s["deep_letter"])]
            ordr[i] = cnt[i, "ACGT".index(s["ordinary_letter"])]
            tv[i] = s["transversion"] == "1"
        cov = (deep + ordr) > 0
        n_cov = int(cov.sum()); n_cov_tv = int((cov & tv).sum())
        d_all = int(deep.sum()); o_all = int(ordr.sum())
        d_tv = int(deep[tv].sum()); o_tv = int(ordr[tv].sum())
        f_all = d_all / (d_all + o_all) if d_all + o_all else np.nan
        f_tv = d_tv / (d_tv + o_tv) if d_tv + o_tv else np.nan
        if n_cov < 5:
            basis = "none"; c = "Too low coverage"
        elif n_cov_tv >= 5:
            basis = "transversions (damage-safe)"; c = call(n_cov_tv, f_tv)
        else:
            basis = "all sites (fewer than 5 transversion sites covered; damage not excluded)"
            c = call(n_cov, f_all)
        hl = []
        if nm == "34kb_afr10_ge50_chr10_66426000": hl.append("chr10 Block D")
        if nm == "20kb_afr10_ge42_chr13_105866000": hl.append("chr13 hotspot")
        if nm == "34kb_afr08_ge65_chr17_4586000": hl.append("chr17 young-split")
        if nm == "34kb_afr10_ge50_chr10_57462000": hl.append("chr10:57,462,000")
        if nm in PAPUAN: hl.append("Papuan-shared")
        c_all = call(n_cov, f_all)
        rows.append(dict(
            sample=sid, sample_label=smp["label"], place=smp["place"], age=smp["age"], data_type=smp["data_type"],
            stretch_no=k, stretch="chr" + nm.split("_chr")[1].replace("_", ":"), stretch_id=nm,
            highlight="; ".join(hl),
            n_diag_sites=len(P), n_diag_tv_sites=int(tv.sum()),
            covered_diag_sites=n_cov, covered_tv_sites=n_cov_tv,
            deep_reads_all=d_all, ordinary_reads_all=o_all,
            deep_read_fraction_all=round(float(f_all), 3) if np.isfinite(f_all) else "",
            deep_reads_tv=d_tv, ordinary_reads_tv=o_tv,
            deep_read_fraction_tv=round(float(f_tv), 3) if np.isfinite(f_tv) else "",
            median_depth_diag=float(np.median(cnt.sum(1))),
            call_basis=basis, call=c, call_using_all_sites=c_all,
            damage_sensitive_flag=("yes" if c != c_all else "no")))
cols = list(rows[0].keys())
with open(O + "ancient_africa_34_matrix.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows: fh.write("\t".join(str(r[c]) for c in cols) + "\n")
print(len(rows), "rows")
for smp in samples:
    rr = [r for r in rows if r["sample"] == smp["id"]]
    if rr: print(smp["id"], len(rr), dict(collections.Counter(r["call"] for r in rr)))
