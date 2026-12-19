#!/usr/bin/env python3
"""GD-66 main: local clock + rooted trees for 8 loci. UNTESTED HYPOTHESIS WORK."""
import sys, json, csv, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
from trees_lib import *
TL = sys.modules["trees_lib"]

def f(x, nd=3):
    try:
        x = float(x); return round(x, nd) if x == x else ""
    except: return ""

rows = []; trees_out = {}; details = {}
for st in LOCI:
    R = build(st); S = R["S"]; L = R["L"]; ch = APE[st]["ch"]
    b, e = R["b"], R["e"]
    anc = S["ape_anc"]; Hs = S["ref"]
    base = (Hs > 0) & (anc > 0)
    cpg = cpg_mask(Hs, anc)
    # ---------- local clock
    ap = APE[st]; d = D34[st]
    def div(x, y, m):
        mm = m & (x > 0) & (y > 0); return float((x[mm] != y[mm]).mean()) if mm.sum() else np.nan, int(mm.sum())
    dHC, nHC = div(Hs, S["ape_C"], base)
    # human-line proxy: human vs ape ancestor
    dHA, _ = div(Hs, anc, base)
    # tv fraction among human-ancestor diffs and among human-chimp diffs
    mm = base & (S["ape_C"] > 0) & (Hs != S["ape_C"])
    tvf_hc = float(tvmask(Hs[mm], S["ape_C"][mm]).mean()) if mm.sum() else np.nan
    mm2 = base & (Hs != anc)
    tvf_ha = float(tvmask(Hs[mm2], anc[mm2]).mean()) if mm2.sum() else np.nan
    cpg_frac_hc = float(cpg[mm].mean()) if mm.sum() else np.nan
    # deep vs den differences: types
    bd = S["afr_deep"]; dn = S["denisovan"]
    m = base & (bd > 0) & (dn > 0)
    dif = m & (bd != dn)
    ndiff = int(dif.sum()); ntv = int((dif & tvmask(bd, dn)).sum()); ncpg = int((dif & cpg).sum())
    ndmg = int(sum(1 for i in np.where(dif)[0] if {int(bd[i]), int(dn[i])} in ({67, 84}, {71, 65})))
    # deep vs papuan / ballito diffs
    def nd(x, y):
        mm = base & (x > 0) & (y > 0); return int((x[mm] != y[mm]).sum()), int(mm.sum())
    # mutation spectrum: fraction of human-chimp diffs that are CpG transitions (fast-changing)
    # ---------- recombination
    W = e - b + 1
    vd = bw.values("chr" + ch, b, e + 1, numpy=True); vd = vd[~np.isnan(vd)]
    dec = float(vd.mean()) if len(vd) else np.nan
    pyr = wmean_pyr(ch, b, e + 1)
    bgd, bgp = bg_windows(ch, W)
    pdec = float((bgd < dec).mean() * 100) if len(bgd) else np.nan
    ppyr = float((bgp < pyr).mean() * 100) if len(bgp) and pyr == pyr else np.nan
    hd, coremax = hot_dist(ch, b, e + 1)
    # genome-wide background means (decode)
    rows_clock = dict(
        locus=st, label=("chr10 Block D" if st == "chr10_66426000" else st.replace("_", ":")), genes=ap["genes"],
        d_HC=f(ap["d_HC"], 5), d_HC_baseline=0.01302, ratio_chimp=ap["ratio_chimp"], ratio_bonobo=ap["ratio_bonobo"],
        ratio_gorilla=ap["ratio_gorilla"], ratio_orangutan=ap["ratio_orangutan"], ape_rate_ratio=ap["ape_rate_ratio_gorilla_orang_mean"],
        local_tv_fraction_human_chimp=f(tvf_hc), tv_fraction_human_vs_ape_ancestor=f(tvf_ha), cpg_share_of_human_chimp_diffs=f(cpg_frac_hc),
        deep_vs_den_diffs=ndiff, deep_vs_den_sites=int(m.sum()), deep_vs_den_tv=ntv, deep_vs_den_CpG=ncpg, deep_vs_den_Ct_or_Ga=ndmg,
        split_all_apecal_Ma=d["split_den_apecal_Ma_all"], split_noncpg_apecal_Ma=d["split_den_apecal_Ma_noncpg"], split_tv_scaled_apecal_Ma=d["split_den_apecal_Ma_tv_scaled"],
        split_uncal_Ma=d["split_den_uncal_Ma_all"], deep_vs_ord_split_apecal_Ma=d["split_blk_ord_apecal_Ma"],
        decode_cMMb=f(dec), decode_pctile_chr=f(pdec, 1), pyrho_yri_cMMb=f(pyr), pyrho_pctile_chr=f(ppyr, 1),
        dist_nearest_hotspot_bp=hd, core_max_decode_1kb_cMMb=f(coremax, 2),
        deep_vs_papuan=nd(bd, S["papuan_deep"]) if S["papuan_deep"] is not None else "",
        deep_vs_ballito=nd(bd, S["ballito"]), ord_vs_ballito=nd(S["afr_ord"], S["ballito"]), n_papuan_carriers=R["npap"],
        ballito_status=S34[st]["ballito_status"], den_match_blk_diag=S34[st]["den_match_blk"], step1_clue=d["step1_clue"],
    )
    rows.append(rows_clock)
    # ---------- trees
    names = ["ape_anc", "afr_deep", "afr_ord"]
    if S["papuan_deep"] is not None and R["npap"] >= 2: names.append("papuan_deep")
    ball_deep = None
    if S34[st]["ballito_status"].startswith("present"):
        names.append("ballito"); ball_deep = True
    names += ["denisovan", "vindija", "altai_nea", "chagyrskaya"]
    if S34[st]["ballito_status"].startswith("not seen"):
        names.append("ballito")
    seqs = {n: S[n] for n in names}
    sites_all = np.where(base)[0]
    sites_nc = np.where(base & ~cpg)[0]
    res = {}
    for mode, sites in (("all", sites_all), ("noncpg", sites_nc), ("tv", sites_all)):
        tr, Dm, Nm, sup, boots = build_tree(seqs, names, sites, mode, 200)
        alln = frozenset(names)
        ratio = float(ap["ape_rate_ratio_gorilla_orang_mean"] or 1)
        scale = 1000.0 / ratio  # pairwise-distance -> Ma (time on branch), ape-calibrated
        deepset = frozenset(n for n in names if n in ("afr_deep", "papuan_deep", "denisovan") or (n == "ballito" and ball_deep))
        others = alln - deepset - {"ape_anc"}
        # is deepset a rooted clade?
        clades = rooted_clades(tr)
        is_clade = deepset in clades
        sup_deep = clade_support(boots, deepset) if len(deepset) >= 2 else np.nan
        # deep + den only
        dd = frozenset(n for n in names if n in ("afr_deep", "denisovan"))
        sup_dd = clade_support(boots, dd)
        # ordinary + neanderthals clade
        ordn = frozenset(n for n in names if n in ("afr_ord", "vindija", "altai_nea", "chagyrskaya"))
        sup_ordn = clade_support(boots, ordn)
        groups, node = first_split_report(tr, "ape_anc")
        # deepest branch: which leaves split first from root ingroup? report root's ingroup children
        res[mode] = dict(newick_Ma=attach_support_newick(tr, sup, alln, scale),
                         dist_per10kb={names[i] + "|" + names[j]: round(10000 * Dm[i, j], 2) for i in range(len(names)) for j in range(i + 1, len(names))},
                         deep_group=sorted(deepset), deep_group_is_clade=bool(is_clade), deep_group_boot=f(sup_deep),
                         afrdeep_den_clade_boot=f(sup_dd), ordinary_plus_neanderthals_clade_boot=f(sup_ordn),
                         first_split_from_root=groups,
                         root_children=[sorted(leaves(c)) for c in tr.ch],
                         support={"+".join(sorted(k)): round(v, 3) for k, v in sup.items()})
        if mode == "all":
            TL.__dict__.setdefault("TREEOBJ", {})[st] = (tr, sup, names, scale, deepset, ball_deep)
    trees_out[st] = res
    print("==", st, rows_clock["label"], "| diffs deep-den", ndiff, "tv", ntv, "cpg", ncpg, "| tvfrac", f(tvf_hc), "| decode", f(dec), f(pdec, 0), "pyrho", f(pyr), f(ppyr, 0), "hot", hd)
    for mode in res:
        r_ = res[mode]
        print("   [%s] %s" % (mode, r_["newick_Ma"]))
        print("      deep group", r_["deep_group"], "clade", r_["deep_group_is_clade"], "boot", r_["deep_group_boot"], "| deep+den boot", r_["afrdeep_den_clade_boot"], "| ord+nea boot", r_["ordinary_plus_neanderthals_clade_boot"], "| first split", r_["first_split_from_root"])

import pickle
pickle.dump(dict(rows=rows, trees=trees_out, TREEOBJ=TL.__dict__.get("TREEOBJ")), open(OUT + "scratch_gd66.pkl", "wb"))
