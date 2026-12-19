#!/usr/bin/env python3
"""Check 3b (genes): are the verified 'neither/ghost' stretches closer than expected to immune, mucin or
olfactory-receptor genes?  Background = all Tier-1 catalog loci that are not ghost stretches, plus the
fraction of the genome within 50 kb of such genes (1-kb grid over RefSeq genes). UNTESTED HYPOTHESIS WORK."""
import gzip, json, re, collections
import numpy as np
from scipy.stats import fisher_exact
FU = "/workspace/ghost-dna/catalog/followup/"
G = collections.defaultdict(list)
for l in gzip.open(FU + "scratch/ncbiRefSeq_hg19.txt.gz", "rt"):
    t = l.split("\t"); ch = t[2]
    if not re.fullmatch(r"chr(\d+)", ch): continue
    G[ch[3:]].append((int(t[4]), int(t[5]), t[12]))
IMM = re.compile(r"^(HLA-|IL\d|IL[A-Z]|IFN|TLR\d|KIR\d|SIGLEC|CCL\d|CCR\d|CXCL|CXCR|DEFB|DEFA|FCGR|FCGRT|LILR|CD\d|CLEC|NLRP|NOD\d|TRIM\d|OAS\d|MX\d|IFITM|IGH|IGK|IGL|TRB|TRA|TAP\d|C[1-9]$|CFH|CFI|MBL2|PGLYRP|LYZ|CAMP|BPIF|LBP|TNFSF|TNFRSF)")
def cls(name):
    s = set()
    if re.fullmatch(r"OR\d+[A-Z]*\d*[A-Z]*P?", name) or name.startswith("OR"): s.add("olfactory")
    if re.match(r"^MUC\d", name): s.add("mucin")
    if IMM.match(name): s.add("immune")
    return s
counts = collections.Counter()
for ch in G:
    for a, b, n in G[ch]:
        for c in cls(n): counts[c] += 1
print("gene counts", dict(counts))
def near(ch, s, e, pad=50000):
    hits = set(); names = []
    for a, b, n in G.get(ch, []):
        if b >= s - pad and a <= e + pad:
            c = cls(n)
            if c: hits |= c; names.append(n)
    ov = [n for a, b, n in G.get(ch, []) if b >= s and a <= e]
    return hits, names, ov
R3 = [json.loads(l) for l in open(FU + "results/check3_neither_tier2.jsonl")]
ghost = [r for r in R3 if r["verdict"] == "Verified-Deep-Ghost"]
old = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier2_verified.jsonl")]
ids = {r["id"] for r in ghost}
for r in old:
    if r.get("verdict") == "Verified-Deep-Ghost" and r["id"] not in ids: ghost.append(r); ids.add(r["id"])
arch = [r for r in old if str(r.get("verdict", "")).startswith(("Verified-Denisovan", "Verified-Neanderthal", "Verified-Both")) or "closer" in str(r.get("verdict", ""))]
T1 = [json.loads(l) for l in open(FU + "results/tier1_eval.jsonl")]
bg = [r for r in T1 if r.get("arch_type") != "Neither/Ghost" and "id" in r and "pos0" in r]
out = {"n_ghost": len(ghost), "n_archaic_verified": len(arch), "n_tier1_nonghost_background": len(bg)}
def frac(lst):
    c = collections.Counter(); det = []
    for r in lst:
        h, names, ov = near(str(r["ch"]), int(r["pos0"]), int(r["pos1"]))
        for k in h: c[k] += 1
        if h: c["any"] += 1; det.append((r["id"], sorted(set(names))))
    return c, det
cg, dg = frac(ghost); ca, _ = frac(arch); cb, _ = frac(bg)
# genome fraction within 50 kb of each class: 1-kb grid
tot = 0; gc = collections.Counter()
for ch, genes in G.items():
    L = max(b for a, b, n in genes) + 100000
    grid = {k: np.zeros(L // 1000 + 2, bool) for k in ("olfactory", "mucin", "immune")}
    for a, b, n in genes:
        for k in cls(n):
            grid[k][max(0, (a - 50000) // 1000):(b + 50000) // 1000 + 1] = True
    anyg = grid["olfactory"] | grid["mucin"] | grid["immune"]
    # restrict to covered chromosome span approximated by last gene
    tot += len(anyg)
    for k in grid: gc[k] += int(grid[k].sum())
    gc["any"] += int(anyg.sum())
out["genome_fraction_within_50kb"] = {k: round(v / tot, 4) for k, v in gc.items()}
for k in ("immune", "mucin", "olfactory", "any"):
    row = {"ghost": [cg[k], len(ghost)], "archaic_verified": [ca[k], len(arch)], "tier1_nonghost": [cb[k], len(bg)]}
    if len(bg):
        row["fisher_p_ghost_vs_tier1_nonghost"] = round(float(fisher_exact([[cg[k], len(ghost) - cg[k]], [cb[k], len(bg) - cb[k]]])[1]), 4)
    out[k] = row
out["ghost_loci_near_immune_mucin_olfactory"] = dg
json.dump(out, open(FU + "results/check3c_gene_enrichment.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "ghost_loci_near_immune_mucin_olfactory"}, indent=1)); print(dg)
