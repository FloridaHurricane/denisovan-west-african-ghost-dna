# Stage Z4: plan the 11 solid Denisovan-matching loci (chr10_D + 10 from Stage Y2)
import json, numpy as np
Y2 = "/workspace/ghost-dna/followup/stageY2/"
SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
A = json.load(open(Y2 + "results/stageY2_block_archaic.json"))
T = json.load(open(Y2 + "results/stageY2_tally.json"))
loci_meta = {l["name"]: l for l in json.load(open("/workspace/ghost-dna/followup/stageY/results/loci_fetch.json"))}

targets = [
    dict(name="chr10_D", ch="10", b38=64664651, e38=64698911, s19=66424408, e19=66458668, kind="African-only", note="Block D (34.3 kb tract)")
]

solid_names = [nm for nm, tier in T["tiers"].items() if tier == "solid" and nm != "chr10_D"]
for nm in solid_names:
    z = np.load(SL + nm + ".npz")
    a = np.load(Y2 + "archaic/" + nm + ".npz")
    pos = z["pos"]; pos19 = a["pos19"]
    # find best Denisovan-like block (prefer African-only, else Papuan/non-African or Africa-mostly)
    blks = [b for b in A[nm]["blocks"] if b["verdict"].startswith("Denisovan-like (near")]
    # also keep all Denisovan-like blocks (e.g. chr9_118072 has both African-only and Papuan!)
    afr_blks = [b for b in blks if b["kind"] == "African-only" or b["OutOfAfrica"][0]/b["OutOfAfrica"][1] <= 0.005]
    best = max(afr_blks, key=lambda b: b["metrics"]["diag_allele_shared"]["den"][1]) if afr_blks else max(blks, key=lambda b: b["metrics"]["diag_allele_shared"]["den"][1])
    # get window span (full slice, ~40-65 kb, or tract span)
    b38, e38 = int(pos.min()), int(pos.max())
    valid19 = pos19[pos19 > 0]
    s19, e19 = int(valid19.min()), int(valid19.max())
    targets.append(dict(
        name=nm, ch=str(z["ch"]), b38=b38, e38=e38, s19=s19, e19=e19,
        kind=best["kind"], best_cluster=best["cluster"], best_n=best["n"],
        tract_kb=best["tract_kb"], diag_n=best["metrics"]["diag_allele_shared"]["den"][1],
        has_both_afr_and_pap=any(b["kind"]=="African-only" for b in blks) and any(b["kind"]=="non-African" for b in blks)
    ))

json.dump(targets, open("/workspace/ghost-dna/followup/stageZ4/results/targets.json", "w"), indent=2)
for t in targets:
    print(f"{t['name']:14s} chr{t['ch']:2s} hg38:{t['b38']}-{t['e38']} ({(t['e38']-t['b38'])/1e3:.1f}kb) hg19:{t['s19']}-{t['e19']} {t['kind']:12s} tract={t.get('tract_kb')}")
