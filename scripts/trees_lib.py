#!/usr/bin/env python3
"""GD-66: local-clock / DNA-shuffling check + rooted NJ family trees (200 bootstraps) for 8 Denisovan-looking stretches.
Uses only data already on disk. UNTESTED HYPOTHESIS WORK. Single-threaded."""
import sys, csv, json, numpy as np, pyBigWig
sys.path.insert(0, "/workspace/ghost-dna/catalog/denisovan_origin/trees")
from build_seqs import build, LOCI, ids, AD, G, O, A
OUT = O + "trees/"
rng = np.random.default_rng(66)
APE = {r["id"][16:]: r for r in csv.DictReader(open(A + "ape_check_34.tsv"), delimiter="\t")}
D34 = {r["id"][16:]: r for r in csv.DictReader(open(O + "denisovan_origin_34.tsv"), delimiter="\t")}
S34 = {r["stretch"]: r for r in csv.DictReader(open(O + "denisovan_origin_step3_step4.tsv"), delimiter="\t")}
FOSSIL = 0.065 / 2
PUR = {65, 71}
LABEL = {"ape_anc": "Ape ancestor (outgroup)", "afr_deep": "African deep copy", "afr_ord": "African ordinary copy",
         "papuan_deep": "Papuan deep copy", "ballito": "Ballito Bay (ancient S. African)", "denisovan": "Altai Denisovan",
         "vindija": "Vindija Neanderthal", "altai_nea": "Altai Neanderthal", "chagyrskaya": "Chagyrskaya Neanderthal"}

def tvmask(x, y):
    pur = np.isin(x, [65, 71]); pur2 = np.isin(y, [65, 71]); return pur != pur2
def cpg_mask(H, anc):
    L = len(H); m = np.zeros(L, bool)
    for s in (H, anc):
        c = (s == 67); g = (s == 71)
        m[:-1] |= c[:-1] & g[1:]; m[1:] |= g[1:] & c[:-1]
    return m

# ---------------- recombination maps
bw = pyBigWig.open(G + "catalog/followup5/maps/decode2019_recombAvg_hg38.bw")
_pyr = {}
def pyrho(ch):
    if ch not in _pyr:
        arr = []
        for l in open(G + "catalog/followup5/maps/hg38/YRI/YRI_recombination_map_hg38_chr_%s.bed" % ch):
            if l.startswith("#"): continue
            t = l.split(); arr.append((int(t[1]), int(t[2]), float(t[3])))
        _pyr[ch] = np.array(arr)
    return _pyr[ch]
def wmean_pyr(ch, s, e):
    a = pyrho(ch); m = (a[:, 1] > s) & (a[:, 0] < e)
    if not m.any(): return np.nan
    ov = np.minimum(a[m, 1], e) - np.maximum(a[m, 0], s)
    return float((a[m, 2] * ov).sum() / ov.sum() * 1e8)  # cM/Mb
_bg = {}
def bg_windows(ch, W):
    key = (ch, W)
    if key in _bg: return _bg[key]
    L = bw.chroms("chr" + ch); dec = []; pyr = []
    for s in range(0, L - W, W):
        v = bw.values("chr" + ch, s, s + W, numpy=True); v = v[~np.isnan(v)]
        if len(v) >= 0.8 * W: dec.append(float(v.mean()))
        p = wmean_pyr(ch, s, s + W)
        if p == p: pyr.append(p)
    _bg[key] = (np.array(dec), np.array(pyr)); return _bg[key]
HOT = 10.0  # deCODE cM/Mb threshold used here to call a 'cut-here' spot
def hot_dist(ch, s, e):
    L = bw.chroms("chr" + ch); a = max(0, s - 2000000); z = min(L, e + 2000000)
    v = bw.values("chr" + ch, a, z, numpy=True); v = np.nan_to_num(v, nan=0.0)
    # smooth 1 kb
    k = 1000; cs = np.convolve(v, np.ones(k) / k, mode="same")
    hot = np.where(cs >= HOT)[0] + a
    inside = hot[(hot >= s) & (hot <= e)]
    core = cs[s - a:e - a]
    if len(hot) == 0: return np.nan, float(core.max()) if len(core) else np.nan
    d = 0 if len(inside) else int(min(np.min(np.abs(hot - s)), np.min(np.abs(hot - e))))
    return d, float(core.max()) if len(core) else np.nan

# ---------------- trees
def pdist(seqs, sites, mode):
    n = len(seqs); Dm = np.zeros((n, n)); Nm = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            x = seqs[i][sites]; y = seqs[j][sites]
            ok = (x > 0) & (y > 0); diff = ok & (x != y)
            if mode == "tv": diff = diff & tvmask(x, y)
            Dm[i, j] = Dm[j, i] = diff.sum() / max(ok.sum(), 1); Nm[i, j] = Nm[j, i] = ok.sum()
    return Dm, Nm

class Node:
    __slots__ = ("name", "ch", "ln", "up")
    def __init__(s, name=None): s.name = name; s.ch = []; s.ln = []; s.up = 0.0

def nj(Dm, names):
    n = len(names); nodes = [Node(nm) for nm in names]; D = Dm.astype(float).copy(); act = list(range(n))
    while len(act) > 2:
        m = len(act); sub = D[np.ix_(act, act)]; r = sub.sum(1)
        Q = (m - 2) * sub - r[:, None] - r[None, :]; np.fill_diagonal(Q, np.inf)
        a, b = np.unravel_index(np.argmin(Q), Q.shape)
        i, j = act[a], act[b]; dij = D[i, j]
        li = 0.5 * dij + (r[a] - r[b]) / (2 * (m - 2)); lj = dij - li
        u = Node(); u.ch = [nodes[i], nodes[j]]; u.ln = [max(li, 0.0), max(lj, 0.0)]
        nodes.append(u); k = len(nodes) - 1
        D = np.pad(D, ((0, 1), (0, 1)))
        for x in act:
            if x in (i, j): continue
            D[k, x] = D[x, k] = 0.5 * (D[i, x] + D[j, x] - dij)
        act = [x for x in act if x not in (i, j)] + [k]
    i, j = act; u = Node(); u.ch = [nodes[i], nodes[j]]; u.ln = [D[i, j] / 2, D[i, j] / 2]
    return u

def leaves(nd):
    if not nd.ch: return [nd.name]
    out = []; [out.extend(leaves(c)) for c in nd.ch]; return out

def reroot_on_outgroup(root, og):
    # find edge leading to outgroup leaf; root goes on that edge
    def find(nd):
        for k, c in enumerate(nd.ch):
            if not c.ch and c.name == og: return nd, k
            if c.ch:
                f = find(c)
                if f: return f
    par, k = find(root)
    ogleaf = par.ch[k]; d = par.ln[k]
    # collect path from par up to old root: easier rebuild via parent pointers
    parent = {}
    def walk(nd):
        for c in nd.ch: parent[id(c)] = nd; walk(c)
    walk(root)
    # detach outgroup
    others = [(c, l) for kk, (c, l) in enumerate(zip(par.ch, par.ln)) if kk != k]
    # build chain of nodes from par to old root
    chain = [par]
    while id(chain[-1]) in parent: chain.append(parent[id(chain[-1])])
    # length of edge between chain[t] and chain[t+1]
    def elen(a, b):
        for c, l in zip(a.ch, a.ln):
            if c is b: return l
        for c, l in zip(b.ch, b.ln):
            if c is a: return l
    newroot = Node(); newroot.ch = [ogleaf]; newroot.ln = [d / 2]
    prev = newroot; prev_len_pending = d / 2
    # side of par excluding outgroup: if par has >2 children keep par, else collapse
    cur = par
    # children of par excluding outgroup and excluding next in chain
    for t in range(len(chain)):
        cur = chain[t]
        nxt = chain[t + 1] if t + 1 < len(chain) else None
        kids = [(c, l) for c, l in zip(cur.ch, cur.ln) if not (not c.ch and c.name == og) and c is not nxt and not (t > 0 and c is chain[t - 1])]
        if t > 0:
            # the edge to previous chain node carries the subtree built; handled below
            pass
        if nxt is None:
            # old root: its children except the chain predecessor become children of prev (merge lengths)
            for c, l in kids:
                prev.ch.append(c); prev.ln.append(l + prev_len_pending)
            prev_len_pending = None
        else:
            if len(kids) == 0:
                prev_len_pending += elen(cur, nxt)
            else:
                mid = Node(); mid.ch = [c for c, l in kids]; mid.ln = [l for c, l in kids]
                prev.ch.append(mid); prev.ln.append(prev_len_pending)
                prev = mid; prev_len_pending = elen(cur, nxt)
    return newroot

def splits(root, allnames):
    res = {}
    def rec(nd):
        if not nd.ch: return frozenset([nd.name])
        s = set()
        for c in nd.ch: s |= rec(c)
        fs = frozenset(s)
        comp = frozenset(allnames) - fs
        key = fs if len(fs) < len(comp) or (len(fs) == len(comp) and sorted(fs) < sorted(comp)) else comp
        if 1 < len(key) < len(allnames) - 1 or len(key) == len(allnames) - 1:
            res[key] = res.get(key, 0)
        return s
    # include support lengths
    def rec2(nd):
        if not nd.ch: return frozenset([nd.name]), 0.0
        s = set()
        for c in nd.ch: s |= rec2(c)[0]
        return frozenset(s), 0
    rec(root)
    return set(res)

def norm_split(fs, allnames):
    comp = frozenset(allnames) - fs
    return min([fs, comp], key=lambda x: (len(x), sorted(x)))

def rooted_clades(root):
    out = []
    def rec(nd):
        if not nd.ch: return frozenset([nd.name])
        s = frozenset().union(*[rec(c) for c in nd.ch]); out.append(s); return s
    rec(root); return out

def newick(nd, scale):
    if not nd.ch: return nd.name
    return "(" + ",".join(newick(c, scale) + ":%.4f" % (l * scale) for c, l in zip(nd.ch, nd.ln)) + ")"

def side_of_root(root, og):
    # children of root: outgroup leaf and the rest
    rest = [c for c in root.ch if not (not c.ch and c.name == og)]
    return rest

def first_split_report(root, og):
    """returns list of groups hanging off the root's ingroup side"""
    rest = side_of_root(root, og)
    if len(rest) == 1 and rest[0].ch:
        node = rest[0]
        return [sorted(leaves(c)) for c in node.ch], node
    return [sorted(leaves(c)) for c in rest], root

def build_tree(seqs_d, names, sites, mode, nboot=200):
    seqs = [seqs_d[n] for n in names]
    Dm, Nm = pdist(seqs, sites, mode)
    tr = reroot_on_outgroup(nj(Dm, names), "ape_anc")
    alln = frozenset(names)
    base_splits = {norm_split(s, alln) for s in splits(tr, names) if len(s) < len(names)}
    base_clades = [s for s in rooted_clades(tr)]
    cnt_s = {s: 0 for s in base_splits}
    cnt_deep = 0; cnt_deep_nb = 0
    deep = frozenset(n for n in names if n in ("afr_deep", "papuan_deep", "denisovan", "ballito_deep"))
    boot_deep_sets = []
    for bcount in range(nboot):
        bs = rng.choice(sites, size=len(sites), replace=True)
        Db, _ = pdist(seqs, bs, mode)
        tb = reroot_on_outgroup(nj(Db, names), "ape_anc")
        sb = {norm_split(s, alln) for s in splits(tb, names)}
        for s in cnt_s:
            if s in sb: cnt_s[s] += 1
        cb = rooted_clades(tb)
        boot_deep_sets.append(cb)
    sup = {s: cnt_s[s] / nboot for s in cnt_s}
    return tr, Dm, Nm, sup, boot_deep_sets

def clade_support(boots, clade):
    return float(np.mean([clade in cb for cb in boots]))

def attach_support_newick(nd, sup, alln, scale):
    def rec(x):
        if not x.ch: return x.name
        s = frozenset(leaves(x)); key = norm_split(s, alln)
        lab = "" if len(s) == len(alln) else ("%d" % round(100 * sup.get(key, 0)))
        return "(" + ",".join(rec(c) + ":%.3f" % (l * scale) for c, l in zip(x.ch, x.ln)) + ")" + lab
    return rec(nd) + ";"
