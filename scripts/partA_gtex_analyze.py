#!/usr/bin/env python3
"""GD-76 Part A step 4 analysis: match GTEx v8 significant eQTLs/sQTLs to diagnostic deep-copy SNPs (exact position+alleles, hg38)
and compute r^2 in African haplotypes between each GTEx QTL variant and the deep-copy cluster. UNTESTED HYPOTHESIS WORK."""
import csv, json, glob, os, numpy as np
from collections import defaultdict
G = "/workspace/ghost-dna/"; CAT = G + "catalog/"; O = CAT + "traits_and_two_waves/"; C = O + "scratch/gtex/"
ref = {r["id"]: r for r in csv.DictReader(open(CAT + "superarchaic_overlap/superarchaic_inversions_genes_34.tsv"), delimiter="\t")}
ann = list(csv.DictReader(open(O + "diagnostic_deep_snps_34_annotated.tsv"), delimiter="\t"))
lab = json.load(open(CAT + "denisovan_origin/scratch/step34/sample_labels.json"))
is1kg = np.array([lab[i // 2][0] == "1KG" for i in range(8182)])
def r2(x, y):
    if x.std() == 0 or y.std() == 0: return float("nan")
    return float(np.corrcoef(x, y)[0, 1] ** 2)
out = []
for nm, s in ref.items():
    fe = C + "eqtl_%s.json" % nm
    if not os.path.exists(fe): print("missing", nm); continue
    eq = json.load(open(fe))
    sq = []
    fs = C + "sqtl_%s.json" % nm
    if os.path.exists(fs):
        for g, v in json.load(open(fs)).items(): sq += [dict(x, _gene=g) for x in v["rows"]]
    w = np.load(CAT + "denisovan_origin/windows/%s.npz" % nm); c = np.load(CAT + "denisovan_origin/scratch/step34/core_%s.npz" % nm)
    pos = w["pos"]; H = np.unpackbits(w["H"], axis=1)[:, :8182]
    afr = c["afr_h"]; blk = c["blk_full"]; ordf = c["ord_full"]; afr1 = afr & is1kg
    dg = {int(r["hg38_pos"]): r for r in ann if r["id"] == nm}
    dp = list(dg)
    di = np.where(np.isin(pos, dp))[0]
    groups = defaultdict(list)
    for x in eq: groups[("eQTL", x["variantId"])].append(x)
    for x in sq: groups[("sQTL", x["variantId"])].append(x)
    a0 = int(s["hg38_start"]) - 100000; b0 = int(s["hg38_end"]) + 100000
    for (typ, vid), xs in groups.items():
        parts = vid.split("_"); p = int(parts[1]); ra, aa = parts[2], parts[3]
        if not (a0 <= p <= b0): continue
        x0 = xs[0]
        best = max(xs, key=lambda x: -np.log10(max(x["pValue"], 1e-300)))
        rec = dict(id=nm, qtl_type=typ, variantId=vid, rsid=x0.get("snpId"), pos_hg38=p, ref=ra, alt=aa,
                   inside_stretch=int(s["hg38_start"]) <= p <= int(s["hg38_end"]),
                   n_tissue_gene_pairs=len(xs), genes="|".join(sorted(set(x["geneSymbol"] or "?" for x in xs))),
                   tissues="|".join(sorted(set(x["tissueSiteDetailId"] for x in xs))),
                   best_p=min(x["pValue"] for x in xs), best_tissue=best["tissueSiteDetailId"], best_gene=best["geneSymbol"], best_nes=best["nes"],
                   all_pairs=";".join("%s:%s:nes=%.3f:p=%.2g" % (x["tissueSiteDetailId"], x["geneSymbol"], x["nes"], x["pValue"]) for x in sorted(xs, key=lambda x: x["pValue"]))[:1500])
        if p in dg:
            d = dg[p]
            alleles_match = {ra, aa} == {d["ref"], d["alt"]}
            rec.update(diagnostic_match="exact diagnostic SNP" if alleles_match else "same position, alleles differ", diagnostic_rsid=d["rsid"],
                       deep_allele=d["deep_allele"], denisovan_state=d["denisovan_state"])
        else:
            rec.update(diagnostic_match="not a diagnostic SNP")
        idx = np.where(pos == p)[0]
        if len(idx) and len(ra) == 1 and len(aa) == 1:
            i = idx[0]; g = H[i].astype(float)
            # orient to ALT of local data; if GTEx alt equals local ref, flip
            lr = str(w["ref"][i]); la = str(w["alt"][i])
            rec.update(local_ref=lr, local_alt=la, alt_freq_deep_group=round(float(g[blk].mean()), 3), alt_freq_ordinary_group=round(float(g[ordf].mean()), 3),
                       r2_deep_cluster_allAFR=round(r2(g[afr], blk[afr].astype(float)), 3),
                       r2_deep_cluster_1kGAFR=round(r2(g[afr1], blk[afr1].astype(float)), 3),
                       r2_deep_vs_ordinary_only=round(r2(g[blk | ordf], blk[blk | ordf].astype(float)), 3))
            b = 0.0
            for j in di:
                v = r2(g[afr], H[j, afr].astype(float))
                if v == v and v > b: b = v
            rec["max_r2_with_diagnostic_snp_allAFR"] = round(b, 3)
            rec["ld_status"] = "ok"
        else:
            rec["ld_status"] = "not in local haplotype data or indel"
        out.append(rec)
keys = []
for r in out:
    for k in r:
        if k not in keys: keys.append(k)
def key(r):
    v = r.get("r2_deep_cluster_allAFR")
    return (r["id"], -(v if isinstance(v, float) and v == v else -1))
out.sort(key=key)
with open(O + "gtex_qtl_ld_check_34.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=keys, delimiter="\t"); wr.writeheader(); wr.writerows(out)
print(len(out), "QTL variants")
from collections import Counter
print(Counter((r["qtl_type"], r["diagnostic_match"]) for r in out))
for r in out:
    if r["diagnostic_match"].startswith("exact") or r["diagnostic_match"].startswith("same"):
        print("DIAG", r["id"][16:], r["qtl_type"], r["rsid"], r["pos_hg38"], r["diagnostic_match"], "r2", r.get("r2_deep_cluster_allAFR"), r.get("r2_deep_vs_ordinary_only"), "| best", r["best_gene"], r["best_tissue"], "nes", round(r["best_nes"], 3), "p %.2g" % r["best_p"], "|", r["all_pairs"][:300])
ok = [r for r in out if r.get("ld_status") == "ok" and r["r2_deep_cluster_allAFR"] == r["r2_deep_cluster_allAFR"]]
for r in sorted(ok, key=lambda r: -max(r["r2_deep_cluster_allAFR"], r["r2_deep_vs_ordinary_only"]))[:30]:
    print("LD", r["id"][16:], r["qtl_type"], r["rsid"], r["pos_hg38"], "in" if r["inside_stretch"] else "flank", r["diagnostic_match"], "r2", r["r2_deep_cluster_allAFR"], "r2do", r["r2_deep_vs_ordinary_only"], "| best", r["best_gene"], r["best_tissue"], "nes", round(r["best_nes"], 3), "p %.2g" % r["best_p"])
