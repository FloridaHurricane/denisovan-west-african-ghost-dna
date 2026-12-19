#!/usr/bin/env python3
"""GD-74 Task 3: Patterson's D-statistic sharing tests on the 34 Denisovan-looking stretches (cores), using sequences
already on disk (GD-66 build_seqs: deep/ordinary African consensus, Papuan deep consensus, Altai Denisovan, Vindija
Neanderthal, Ballito Bay A reads, EPO chimp). UNTESTED HYPOTHESIS WORK. Single-threaded."""
import sys, json, csv, numpy as np
from scipy.stats import binomtest
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
import build_seqs as BS
O = "/workspace/ghost-dna/catalog/hprc_and_abba_baba/"
TOP8 = BS.LOCI
S3 = {r["id"]: r for r in csv.DictReader(open(BS.O + "denisovan_origin_step3_step4.tsv"), delimiter="\t")}
BALLITO6 = [k[16:] for k, r in S3.items() if r["ballito_status"].startswith("present")]
PUR = {65, 71}
BASES = np.array([65, 67, 71, 84])

def is_tv(a, b): return (a in PUR) != (b in PUR)
def cpg(seq_list, i, L):
    for s in seq_list:
        if s is None: continue
        if s[i] == 67 and i + 1 < L and s[i + 1] == 71: return True
        if s[i] == 71 and i - 1 >= 0 and s[i - 1] == 67: return True
    return False

DATA = {}
for st, nm in BS.ids.items():
    R = BS.build(st); S = R["S"]
    # ballito base counts per core position (variant sites only; non-variant = reference)
    c = R["c"]; L = R["L"]; b = R["b"]
    bc = np.zeros((L, 4), np.int32); seen = np.zeros(L, bool)
    ii = c["pos"] - b; ok = (ii >= 0) & (ii < L)
    bc[ii[ok]] = c["ballito_cnt"][ok]; seen[ii[ok]] = True
    DATA[st] = dict(S=S, L=L, bc=bc, seen=seen, ballito_present=st in BALLITO6)

def ballito_counts(st, i, allele_pair):
    """returns (n_reads_matching allele1, n matching allele2, depth) ; non-variant site: all reads = reference"""
    D = DATA[st]; S = D["S"]
    if D["seen"][i]:
        cn = D["bc"][i]; dep = int(cn.sum())
        f = [int(cn[np.where(BASES == a)[0][0]]) if a in BASES else 0 for a in allele_pair]
        return f[0], f[1], dep
    ref = S["ref"][i]
    if ref <= 0: return 0, 0, 0
    return None  # not a variant site: reference

def site_patterns(st, p1, p2, p3, tv_only=False, nocpg=False, ballito_as=None, rng=None, per_site=False):
    """Per-site ABBA / BABA contributions (arrays over core positions). ballito_as: 'p2' = Ballito (read-based, expected counts over reads)."""
    D = DATA[st]; S = D["S"]; L = D["L"]
    chimp = S["ape_C"]
    seqs = {"p1": S.get(p1), "p2": S.get(p2), "p3": S.get(p3)}
    AB = np.zeros(L); BA = np.zeros(L)
    for i in range(L):
        o = chimp[i]
        if o <= 0: continue
        vals = {}
        skip = False
        for k, s in seqs.items():
            if ballito_as == k: continue
            if s is None: skip = True; break
            v = s[i]
            if v <= 0: skip = True; break
            vals[k] = v
        if skip: continue
        if ballito_as is None:
            a, b_, c_ = vals["p1"], vals["p2"], vals["p3"]
            if nocpg and cpg([S["ref"], chimp, S["p1"] if "p1" in S else None, seqs["p1"], seqs["p2"], seqs["p3"]], i, L): continue
            if a == c_ and b_ == o and a != o:
                if tv_only and not (is_tv(a, o)): continue
                AB[i] += 1
            elif b_ == c_ and a == o and b_ != o:
                if tv_only and not (is_tv(b_, o)): continue
                BA[i] += 1
        else:
            # read-based expectation
            others = {k: v for k, v in vals.items()}
            ref = S["ref"][i]
            if D["seen"][i]:
                cn = D["bc"][i].astype(float); dep = cn.sum()
                if dep < 4: continue
                fr = {int(BASES[j]): cn[j] / dep for j in range(4)}
            else:
                if ref <= 0: continue
                fr = {int(ref): 1.0}
                dep = 10
            for allele, f in fr.items():
                if f <= 0: continue
                v = dict(others); v[ballito_as] = allele
                a, b_, c_ = v["p1"], v["p2"], v["p3"]
                if nocpg and cpg([S["ref"], chimp, seqs["p1"], seqs["p2"], seqs["p3"]], i, L): continue
                if a == c_ and b_ == o and a != o:
                    if tv_only and not is_tv(a, o): continue
                    AB[i] += f
                elif b_ == c_ and a == o and b_ != o:
                    if tv_only and not is_tv(b_, o): continue
                    BA[i] += f
    return AB, BA

TESTS = [
    ("D1_ordAFR_deepAFR_Denisovan_Chimp", "afr_ord", "afr_deep", "denisovan", None, None),
    ("D2_ordAFR_Ballito_Denisovan_Chimp", "afr_ord", None, "denisovan", "p2", "ballito"),
    ("D3_ordAFR_deepAFR_Vindija_Chimp", "afr_ord", "afr_deep", "vindija", None, None),
    ("D4_Vindija_Denisovan_deepAFR_Chimp", "vindija", "denisovan", "afr_deep", None, None),
]
FILTERS = [("all_sites", False, False), ("transversions_only", True, False), ("no_CpG", False, True), ("transversions_no_CpG", True, True)]

per = {}
for st in BS.ids.values():
    s = st[16:]
    per[s] = {}
    for tname, p1, p2, p3, bas, _ in TESTS:
        for fname, tv, nc in FILTERS:
            if bas is None:
                AB, BA = site_patterns(s, p1, p2, p3, tv, nc)
            else:
                if not DATA[s]["ballito_present"]:
                    AB, BA = None, None
                else:
                    AB, BA = site_patterns(s, p1, "afr_deep", p3, tv, nc, ballito_as="p2")
            per[s][(tname, fname)] = (AB, BA)

def blocks_of(AB, BA, nb):
    L = len(AB); edges = np.linspace(0, L, nb + 1).astype(int)
    return [(AB[edges[j]:edges[j + 1]].sum(), BA[edges[j]:edges[j + 1]].sum()) for j in range(nb)]

def summ(items):
    items = [(a, b) for a, b in items if a is not None]
    if not items: return None
    A = sum(float(np.sum(a)) for a, b in items); B = sum(float(np.sum(b)) for a, b in items)
    D = (A - B) / (A + B) if A + B > 0 else None
    n = A + B
    # binomial test treating counts as independent sites (anti-conservative: sites within a stretch are linked)
    if abs(A - round(A)) < 1e-6 and abs(B - round(B)) < 1e-6 and n > 0:
        p_bin = float(binomtest(int(round(A)), int(round(n)), 0.5).pvalue)
    else: p_bin = None
    # jackknife: leave-one-locus-out across stretches; for a single stretch, leave-one-block-out over 2-kb blocks
    if len(items) == 1:
        nb = max(2, int(np.ceil(len(items[0][0]) / 2000)))
        items = blocks_of(items[0][0], items[0][1], nb); jk_kind = "block_2kb"
    else:
        items = [(float(np.sum(a)), float(np.sum(b))) for a, b in items]; jk_kind = "locus"
    k = len(items); se = None; z = None; pj = None
    if k >= 2 and D is not None:
        vals = []
        for j in range(k):
            aa = A - items[j][0]; bb = B - items[j][1]
            vals.append((aa - bb) / (aa + bb) if aa + bb > 0 else np.nan)
        vals = np.array(vals); m = np.nanmean(vals)
        se = float(np.sqrt((k - 1) / k * np.nansum((vals - m) ** 2)))
        if se > 0:
            z = D / se
            from scipy.stats import norm
            pj = float(2 * norm.sf(abs(z)))
    return dict(jackknife=jk_kind, n_jackknife_units=k, ABBA=round(float(A), 2), BABA=round(float(B), 2), D=None if D is None else round(float(D), 4),
                binomial_p_sites_independent=p_bin, jackknife_se=None if se is None else round(se, 4),
                jackknife_z=None if z is None else round(float(z), 3), jackknife_p=pj)

ALL = [st[16:] for st in BS.ids.values()]
SETS = {"chr13_105866000": ["chr13_105866000"], "chr10_BlockD": ["chr10_66426000"], "top8": TOP8,
        "ballito_present_6": BALLITO6, "all_34": ALL}
out = {}; rows = []
for tname, *_ in TESTS:
    for fname, *_ in FILTERS:
        for sname, loci in SETS.items():
            if tname.startswith("D2") and sname in ("top8", "all_34"):
                loci = [x for x in loci if x in BALLITO6]
            r = summ([per[x][(tname, fname)] for x in loci])
            if r is None: continue
            r["n_loci"] = len([x for x in loci if per[x][(tname, fname)][0] is not None])
            r.update(test=tname, filter=fname, locus_set=sname, loci=";".join(loci))
            rows.append(r)
# per-locus rows
per_rows = []
for s in ALL:
    for tname, *_ in TESTS:
        for fname, *_ in FILTERS:
            ab, ba = per[s][(tname, fname)]
            if ab is None: continue
            ab = float(np.sum(ab)); ba = float(np.sum(ba))
            per_rows.append(dict(locus=s, test=tname, filter=fname, ABBA=round(float(ab), 2), BABA=round(float(ba), 2),
                                 D=round(float((ab - ba) / (ab + ba)), 4) if ab + ba > 0 else None,
                                 ballito_present=s in BALLITO6, top8=s in TOP8))
with open(O + "task3_abbababa_sets.tsv", "w") as f:
    keys = ["test", "filter", "locus_set", "n_loci", "ABBA", "BABA", "D", "binomial_p_sites_independent", "jackknife", "n_jackknife_units", "jackknife_se", "jackknife_z", "jackknife_p", "loci"]
    w = csv.DictWriter(f, fieldnames=keys, delimiter="\t"); w.writeheader(); w.writerows(rows)
with open(O + "task3_abbababa_per_locus.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(per_rows[0]), delimiter="\t"); w.writeheader(); w.writerows(per_rows)
json.dump(dict(ballito_present_6=BALLITO6, top8=TOP8, sets=rows), open(O + "task3_abbababa.json", "w"), indent=1)
print("ballito6", BALLITO6)
for r in rows:
    if r["filter"] in ("all_sites", "transversions_no_CpG"):
        print("%-36s %-20s %-18s n=%2d ABBA=%7s BABA=%7s D=%7s binom_p=%s jk(%s) z=%s p=%s" % (r["test"], r["filter"], r["locus_set"], r["n_loci"], r["ABBA"], r["BABA"], r["D"],
              None if r["binomial_p_sites_independent"] is None else "%.2g" % r["binomial_p_sites_independent"], r["jackknife"], r["jackknife_z"], None if r["jackknife_p"] is None else "%.2g" % r["jackknife_p"]))
