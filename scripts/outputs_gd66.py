#!/usr/bin/env python3
"""GD-66 outputs: TSV, JSON, figure. UNTESTED HYPOTHESIS WORK."""
import sys, json, csv, pickle, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
from trees_lib import *
OUT = O + "trees/"
P = pickle.load(open(OUT + "scratch_gd66.pkl", "rb"))
rows = {r["locus"]: r for r in P["rows"]}; TR = P["trees"]; OBJ = P["TREEOBJ"]

bgd = []; bgp = []
for ch in map(str, range(1, 23)):
    a, b_ = bg_windows(ch, 34001); bgd.append(a); bgp.append(b_)
bgd = np.concatenate(bgd); bgp = np.concatenate(bgp)

def clade_of(tr, names_set):
    return names_set in rooted_clades(tr)

def stem_and_mrca(tr, group, scale):
    """length (My) of the branch leading to the MRCA of group, and root-to-MRCA depth"""
    best = None
    def rec(nd, depth):
        nonlocal best
        s = frozenset(leaves(nd))
        if group <= s and (best is None or len(s) < len(best[0])):
            best = (s, nd, depth)
        for c, l in zip(nd.ch, nd.ln): rec(c, depth + l)
    rec(tr, 0.0)
    s, nd, depth = best
    # stem = length of edge into nd; find parent
    stem = None
    def findp(x):
        nonlocal stem
        for c, l in zip(x.ch, x.ln):
            if c is nd: stem = l
            findp(c)
    findp(tr)
    return (stem or 0.0) * scale, depth * scale, s == group

SHORT = {"ape_anc": "ape ancestor", "afr_deep": "African deep copy", "afr_ord": "African ordinary copy", "papuan_deep": "Papuan deep copy",
         "ballito": "Ballito Bay", "denisovan": "Altai Denisovan", "vindija": "Vindija Neanderthal", "altai_nea": "Altai Neanderthal", "chagyrskaya": "Chagyrskaya Neanderthal"}

out_rows = []; summ = {}
for st in LOCI:
    r = dict(rows[st]); tr, sup, names, scale, deepset, bd = OBJ[st]
    r["decode_pctile_genome"] = round(float((bgd < float(r["decode_cMMb"])).mean() * 100), 1)
    r["pyrho_pctile_genome"] = round(float((bgp < float(r["pyrho_yri_cMMb"])).mean() * 100), 1) if r["pyrho_yri_cMMb"] != "" else ""
    r["hotspot_note"] = "cut-here spot (deCODE >=10 cM/Mb over 1 kb) inside the stretch" if r["dist_nearest_hotspot_bp"] == 0 else ("nearest cut-here spot %.0f kb away" % (r["dist_nearest_hotspot_bp"] / 1000) if r["dist_nearest_hotspot_bp"] == r["dist_nearest_hotspot_bp"] else "")
    for k in ("deep_vs_papuan", "deep_vs_ballito", "ord_vs_ballito"):
        v = r[k]; r[k] = ("%d diffs / %d letters" % tuple(v)) if isinstance(v, tuple) else v
    for mode in ("all", "noncpg", "tv"):
        t = TR[st][mode]
        r["tree_%s_newick_Ma" % mode] = t["newick_Ma"]
        r["tree_%s_deep_group_support_pct" % mode] = round(100 * float(t["deep_group_boot"]), 1) if t["deep_group_boot"] != "" else ""
        r["tree_%s_deep_group_is_clade" % mode] = t["deep_group_is_clade"]
    stem, depth, exact = stem_and_mrca(tr, deepset, scale)
    r["deep_group"] = "+".join(sorted(deepset))
    r["deep_group_shared_branch_My"] = round(stem, 3) if exact else ""
    # root placement
    kids = [sorted(SHORT[x] for x in leaves(c)) for c in tr.ch]
    r["root_children"] = " | ".join(", ".join(k) for k in kids)
    ingroup = [c for c in tr.ch if leaves(c) != ["ape_anc"]]
    first = []
    if len(ingroup) == 1 and ingroup[0].ch:
        first = [sorted(SHORT[x] for x in leaves(c)) for c in ingroup[0].ch]
    r["first_split_after_ape_root"] = " | ".join(", ".join(k) for k in first)
    # distance ape->ingroup split
    r["tips"] = ",".join(names)
    out_rows.append(r)

# chr3 left-part sensitivity
st = "chr3_143410000"; R = build(st); S = R["S"]; base = (S["ref"] > 0) & (S["ape_anc"] > 0)
names = ["ape_anc", "afr_deep", "afr_ord", "papuan_deep", "ballito", "denisovan", "vindija", "altai_nea", "chagyrskaya"]
sites = np.where(base)[0]; sites = sites[sites < 20000]
tr3, Dm, Nm, sup3, boots3 = build_tree({n: S[n] for n in names}, names, sites, "all", 200)
scale3 = 1000 / float(APE[st]["ape_rate_ratio_gorilla_orang_mean"])
ds3 = frozenset(["afr_deep", "papuan_deep", "ballito", "denisovan"])
chr3_left = dict(window="first 20 kb of the 34 kb stretch (hg38 start to +20 kb), where the Altai Denisovan matches the African deep copy",
                 newick_Ma=attach_support_newick(tr3, sup3, frozenset(names), scale3), deep_group_support=round(clade_support(boots3, ds3), 3),
                 deep_group_is_clade=ds3 in rooted_clades(tr3),
                 den_vs_deep_diffs_left20kb=int(((S["denisovan"][:20000] != S["afr_deep"][:20000]) & base[:20000] & (S["denisovan"][:20000] > 0)).sum()),
                 den_called_left20kb=int((base[:20000] & (S["denisovan"][:20000] > 0)).sum()))
stem3, _, ex3 = stem_and_mrca(tr3, ds3, scale3); chr3_left["deep_group_shared_branch_My"] = round(stem3, 3)
OBJ["chr3_left"] = (tr3, sup3, names, scale3, ds3, True)

cols = list(out_rows[0].keys())
with open(OUT + "local_clock_and_trees_8loci.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in out_rows: fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

for r in out_rows:
    print(r["label"], "| deep grp", r["deep_group"], "| support all/noncpg/tv", r["tree_all_deep_group_support_pct"], r["tree_noncpg_deep_group_support_pct"], r["tree_tv_deep_group_support_pct"],
          "| shared branch My", r["deep_group_shared_branch_My"], "| first split:", r["first_split_after_ape_root"], "| recomb genome pct decode", r["decode_pctile_genome"], "pyrho", r["pyrho_pctile_genome"], r["hotspot_note"])
print(json.dumps(chr3_left, indent=1))
pickle.dump(dict(rows=out_rows, chr3_left=chr3_left, OBJ=OBJ), open(OUT + "scratch_gd66_out.pkl", "wb"))
