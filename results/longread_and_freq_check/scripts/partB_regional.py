#!/usr/bin/env python3
"""GD-85 Part B: regional spread of the deep-copy stretches across African groups, from tables already on the box.
Frequencies = share of haplotypes in the deep-copy group (freq_deep_*) from catalog/denisovan_origin/denisovan_origin_step3_step4.tsv
(gnomAD HGDP + 1000 Genomes phased haplotypes). UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
G = "/workspace/ghost-dna/catalog/"; O = G + "longread_and_freq_check/"
cat = {r["id"]: r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t")}
st = {r["id"]: r for r in csv.DictReader(open(G + "denisovan_origin/denisovan_origin_step3_step4.tsv"), delimiter="\t")}
tw = list(csv.DictReader(open(G + "traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t"))
P5 = ["YRI", "ESN", "GWD", "MSL", "LWK"]; WEST = ["YRI", "ESN", "GWD", "MSL"]; HG = ["San", "Mbuti", "Biaka"]
out = []
for r in tw:
    nm = r["id"]; c = cat[nm]; s = st[nm]
    d = float(c["d_blk_ord"]); f = float(c["f_blk_afr"])
    fr = {p: float(s["freq_deep_" + p]) for p in P5 + HG}
    n = {p: int(s["n_haps_" + p]) for p in P5 + HG}
    cnt = {p: int(round(fr[p] * n[p])) for p in P5 + HG}
    west = sum(cnt[p] for p in WEST) / sum(n[p] for p in WEST)
    east = fr["LWK"]
    v = [fr[p] for p in P5]
    hg_present = sum(fr[p] > 0 for p in HG)
    rec = dict(n=r["n"], id=nm, locus=nm[16:], genes=r["genes"], d_blk_ord=d, catalog_f_blk_afr=f,
               ultra_deep_ge34_15=d >= 34.15, band_10_15pct=(0.10 <= f <= 0.15),
               target_8=(d >= 34.15 and 0.10 <= f <= 0.15),
               freq_deep_all_african=float(s["freq_deep_all_african"]))
    for p in P5 + HG: rec["freq_" + p] = fr[p]; rec["carriers_" + p] = cnt[p]; rec["n_haps_" + p] = n[p]
    rec.update(min_5groups=min(v), max_5groups=max(v), max_over_min=round(max(v) / min(v), 2) if min(v) > 0 else None,
               n_of_5_ge5pct=sum(x >= 0.05 for x in v), n_of_5_ge10pct=sum(x >= 0.10 for x in v),
               west_freq_YRI_ESN_GWD_MSL=round(west, 4), east_freq_LWK=east,
               east_over_west=round(east / west, 2) if west > 0 else None,
               hunter_gatherer_groups_with_deep_copy=hg_present,
               top_group=P5[int(np.argmax(v))], top_group_share_of_5group_mean=round(max(v) / np.mean(v), 2))
    out.append(rec)
with open(O + "freq_10_15_regional.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t"); wr.writeheader(); wr.writerows(out)
for r in out:
    if r["ultra_deep_ge34_15"]:
        print(("*8* " if r["target_8"] else "    ") + r["locus"], "f", r["catalog_f_blk_afr"], [r["freq_" + p] for p in P5], "HG", [r["freq_" + p] for p in HG],
              "min/max", r["min_5groups"], r["max_5groups"], ">=5%", r["n_of_5_ge5pct"], ">=10%", r["n_of_5_ge10pct"], "E/W", r["east_over_west"], "top", r["top_group"])
