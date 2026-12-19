#!/usr/bin/env python3
"""GD-77 step 1: diagnostic SNP panel for all 34 Denisovan-looking African stretches.
Reuses the Test #1/#3 diagnostic sites (sites where the African deep copies differ strongly from ordinary African copies)
stored in ../denisovan_origin/scratch/step34/core_*.npz. UNTESTED HYPOTHESIS WORK."""
import numpy as np, glob, csv, os
O = os.path.dirname(os.path.abspath(__file__)) + "/"
SC = "/workspace/ghost-dna/catalog/denisovan_origin/scratch/step34/"
B = "ACGT"
rows = []; summ = []
for f in sorted(glob.glob(SC + "core_*.npz")):
    nm = os.path.basename(f)[5:-4]
    z = np.load(f); d = z["diag"]
    for i in np.where(d)[0]:
        b = chr(int(z["blk_al"][i])); o = chr(int(z["ord_al"][i]))
        tv = (b in "AG") != (o in "AG")
        rows.append(dict(stretch=nm, chrom=str(z["ch"]), hg19_pos=int(z["pos19"][i]), hg38_pos=int(z["pos"][i]),
                         deep_letter=b, ordinary_letter=o, transversion=int(tv),
                         freq_deep_letter_in_deep_copies=round(float(z["pb"][i]), 4),
                         freq_deep_letter_in_ordinary_copies=round(float(z["po"][i]), 4),
                         ancestral=chr(int(z["anc"][i])) if int(z["anc"][i]) in (65, 67, 71, 84) else "N"))
    summ.append((nm, int(d.sum())))
cols = list(rows[0].keys())
with open(O + "diagnostic_panel_34.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows: fh.write("\t".join(str(r[c]) for c in cols) + "\n")
print(len(summ), "stretches", len(rows), "diagnostic sites", sum(r["transversion"] for r in rows), "transversions")
