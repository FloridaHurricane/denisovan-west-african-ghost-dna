# Stage D part 2: does a TRACE-like calling proxy, by itself, deplete the YRI high-frequency excess in "all-human"
# (shared) ghost tracts? UNTESTED-HYPOTHESIS WORK. Demography: ../stageB/sim_masked.py (checkpoint-3/4 Gravel 2011 OOA +
# archaic background; msprime). TRACE proxy (Zhang et al. 2026; preprint doi:10.64898/2026.03.03.709416, main text):
#  - TRACE uses ARGs of contemporary samples only; a haplotype is "archaic" where the branch subtending it at time t is
#    long, i.e. it has not coalesced with any other modern sample by t. Proxy on the TRUE modern-only genealogy: focal
#    leaf's parent time > t (t = 420 ka = 14,483 generations at 29 y; TRACE used t = 15,000 gen at 28 y).
#  - (the old single-threshold rule was replaced; see RULES)
#  - Keep segments >= 50 kb (= 0.05 cM at 1e-8/bp), as TRACE did.
#  - Label: NEA if >= 50% of the called segment overlaps a true Neanderthal-introgressed tract of that haplotype (TRACE
#    labels by derived-allele sharing with archaic genomes), else "Ghost" (includes deep-coalescence/ILS calls).
#  - "Shared" = 1-kb bins with >= 1 Ghost-called haplotype in each of YRI, CEU and CHB (our real-data definition used
#    six populations; only three are simulated).
# Calling rules on the branch crossing t (TRACE emission uses its length and the number of other coalescences in it):
#   span: branch length >= 25,000 gen (~725 ka); ev: >= 100 other coalescent events inside the branch.
#   Picked from pilot runs (N_base false calls ~0-0.5%/hap; A model recall 0.35-0.68 for span, ~0.01 for ev).
# Variants: span (t=420 ka, >=50 kb), span100kb, span_rec70 (segments kept w.p. 0.7), span_lowt (t=350 ka), ev, and truth.
import sys, os, time, json, hashlib, numpy as np, msprime
sys.path.insert(0, "/workspace/ghost-dna/followup/stageB"); import sim_masked as SM
NY, NE = 50, 25
HY = 2 * NY; NMOD = 2 * NY + 4 * NE
BIN = 10000; CH = 5e6; NB = int(CH // BIN)
def tag(ts, dests, t_lo, t_hi, nsamp):
    mig = ts.tables.migrations
    sel = np.where(np.isin(mig.dest, dests) & (mig.time >= t_lo) & (mig.time <= t_hi))[0]
    iv = [[] for _ in range(nsamp)]
    for i in sel:
        l, r, node = mig.left[i], mig.right[i], mig.node[i]
        tree = ts.at(l)
        while True:
            a, b = max(l, tree.interval.left), min(r, tree.interval.right)
            if a < b:
                for s in tree.samples(node):
                    if s < nsamp: iv[s].append((a, b))
            if tree.interval.right >= r or not tree.next(): break
    return iv
def to_mask1k(ivs):
    m = np.zeros(int(CH // 1000) + 1, bool)
    for a, b in ivs: m[int(a // 1000):int(np.ceil(b / 1000))] = True
    return m
def merge(L):
    L = sorted(L); out = []
    for a, b in L:
        if out and a <= out[-1][1] + 1e-6: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
def overlap(a, b, L):
    return sum(max(0, min(b, y) - max(a, x)) for x, y in L)
RULES = {"span25k": lambda e, sp: sp >= 25000, "ev100": lambda e, sp: e >= 100}
# variant: (t in generations, rule, min length bp, keep probability)
VARS = {"span": (14483, "span25k", 5e4, 1.0), "span100kb": (14483, "span25k", 1e5, 1.0), "span_rec70": (14483, "span25k", 5e4, 0.7),
        "span_lowt": (12069, "span25k", 5e4, 1.0), "ev": (14483, "ev100", 5e4, 1.0)}
def one_chunk(p, d, gids, seed):
    rng = np.random.default_rng(seed)
    samples = [msprime.SampleSet(NY, population="YRI", ploidy=2), msprime.SampleSet(NE, population="CEU", ploidy=2),
               msprime.SampleSet(NE, population="CHB", ploidy=2), msprime.SampleSet(1, population="NEA", time=SM.gen(50e3), ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=CH, recombination_rate=SM.RHO, random_seed=seed, record_migrations=True)
    nea = d["NEA"].id; tn = min(SM.gen(50e3), 51e3 / 25 - 1)
    nea_iv = [merge(x) for x in tag(ts, [nea], tn - 1e-6, tn + 1e-6, NMOD)]
    gh_iv = [merge(x) for x in tag(ts, gids, 0, 1e12, NMOD)] if gids else [[] for _ in range(NMOD)]
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=False, random_seed=seed + 1)
    G = ts.genotype_matrix(); pos = ts.tables.sites.position
    kY = G[:, :HY].sum(1); a = G[:, NMOD:].sum(1); del G
    # modern-only genealogy: focal parent times
    _tb = ts.dump_tables(); _tb.migrations.clear(); tm = _tb.tree_sequence().simplify(samples=list(range(NMOD)), filter_sites=True)
    nt = tm.tables.nodes.time
    # For each tree, find branches crossing time t (child time <= t < parent time). Per branch: span = parent - child time,
    # e = number of other coalescent events inside that span (TRACE's two emission features). Rules (see VARS).
    rules_by_t = {}
    for v, (t, rule, minlen, keep) in VARS.items(): rules_by_t.setdefault(t, set()).add(rule)
    run = {(t, r): [None] * NMOD for t in rules_by_t for r in rules_by_t[t]}
    raw = {k: [[] for _ in range(NMOD)] for k in run}
    for tree in tm.trees():
        l, r_ = tree.interval; pre = tree.preorder(); it = np.sort(nt[pre][nt[pre] > 0])
        for t, rs in rules_by_t.items():
            st = [tree.root]
            while st:
                u = st.pop()
                for ch in tree.children(u):
                    if nt[ch] > t: st.append(ch); continue
                    e = np.searchsorted(it, nt[u], 'left') - np.searchsorted(it, nt[ch], 'right'); sp = nt[u] - nt[ch]
                    hits = [rr for rr in rs if RULES[rr](e, sp)]
                    if not hits: continue
                    sm = list(tree.samples(ch))
                    for rr in hits:
                        R = run[(t, rr)]; RW = raw[(t, rr)]
                        for s in sm:
                            if R[s] is not None and abs(R[s][1] - l) < 1e-6: R[s][1] = r_
                            else:
                                if R[s] is not None: RW[s].append(tuple(R[s]))
                                R[s] = [l, r_]
    for k in run:
        for s in range(NMOD):
            if run[k][s] is not None: raw[k][s].append(tuple(run[k][s]))
    calls = {v: [[] for _ in range(NMOD)] for v in VARS}
    for v, (t, rule, minlen, keep) in VARS.items():
        for s in range(NMOD):
            for x, y in raw[(t, rule)][s]:
                if y - x < minlen: continue
                if keep < 1 and rng.random() > keep: continue
                if overlap(x, y, nea_iv[s]) >= 0.5 * (y - x): continue    # labelled NEA
                calls[v][s].append((x, y))
    calls["truth"] = gh_iv
    groups = {"YRI": range(0, HY), "CEU": range(HY, HY + 2 * NE), "CHB": range(HY + 2 * NE, NMOD)}
    sh = {}
    for v, C in calls.items():
        cnt = {g: np.zeros(int(CH // 1000) + 1, int) for g in groups}
        for g, rg in groups.items():
            for s in rg: cnt[g] += to_mask1k(C[s])
        shared = (cnt["YRI"] >= 1) & (cnt["CEU"] >= 1) & (cnt["CHB"] >= 1)
        sh[v] = (shared, cnt["YRI"])
    b1k = (pos // 1000).astype(int); b10 = (pos // BIN).astype(int)
    yp = np.bincount(b10[(kY > 0) & (kY < HY)], minlength=NB)[:NB]; vd = np.bincount(b10[a > 0], minlength=NB)[:NB]
    return dict(kY=kY, a=a, b1k=b1k, b10=b10, yp=yp, vd=vd, sh=sh)
def T_of(k, a):
    T = np.zeros((HY + 1, 3)); np.add.at(T, (k, a), 1); return T
def one_rep(model, seed, nchunk):
    p = SM.MODELS[model]; d = SM.demography(p); gids = [d["G%d" % i].id for i in range(len(p["ghosts"]))]
    rng = np.random.default_rng(seed); chunks = [one_chunk(p, d, gids, int(rng.integers(1, 2**31 - 1))) for _ in range(nchunk)]
    out = {}
    YP = np.concatenate([c["yp"] for c in chunks]).astype(float); VD = np.concatenate([c["vd"] for c in chunks]).astype(float)
    cov = np.stack([YP, VD], 1); sd = cov.std(0) + 1e-9
    Tbin = None
    # per-10kb-bin tables
    Tb = np.zeros((nchunk * NB, HY + 1, 3))
    for ci, c in enumerate(chunks):
        np.add.at(Tb, (ci * NB + np.minimum(c["b10"], NB - 1), c["kY"], c["a"]), 1)
    for v in list(VARS) + ["truth"]:
        for strat, thr in (("any", 1), ("f2", 2), ("f5", 5), ("f10", 10)):
            Tin = np.zeros((HY + 1, 3)); binmask = np.zeros(nchunk * NB, bool); covered = 0
            for ci, c in enumerate(chunks):
                shared, cy = c["sh"][v]; s1k = shared & (cy >= thr)
                m = s1k[np.minimum(c["b1k"], len(s1k) - 1)]
                Tin += T_of(c["kY"][m], c["a"][m]); covered += int(s1k[:-1].sum())
                bm = s1k[:-1].reshape(NB, 10).any(1); binmask[ci * NB:(ci + 1) * NB] = bm
            out["%s|%s|in" % (v, strat)] = Tin; out["%s|%s|bp" % (v, strat)] = covered * 1000.0
            if strat not in ("any", "f5"): continue
            # matched controls: for each run of shared bins, K=10 runs of equal length from non-shared bins (>=1 bin away), nearest on (YRI-poly, Vindija-derived)
            near = binmask | np.r_[binmask[1:], False] | np.r_[False, binmask[:-1]]
            pool = ~near
            for ci in range(nchunk): pool[ci * NB] = pool[ci * NB] and True
            runs = []; i = 0; n = len(binmask)
            while i < n:
                if binmask[i]:
                    j = i
                    while j + 1 < n and binmask[j + 1] and (j + 1) % NB != 0: j += 1
                    runs.append((i, j - i + 1)); i = j + 1
                else: i += 1
            Tc = np.zeros((HY + 1, 3)); Tl = np.zeros((HY + 1, 3)); csp = np.r_[0, np.cumsum(pool)]
            cache = {}
            for i0, L in runs:
                if L not in cache:
                    idx = np.arange(n - L + 1); ok = (csp[idx + L] - csp[idx] == L) & ((idx % NB) + L <= NB)
                    cand = idx[ok]
                    cv = np.array([cov[j:j + L].mean(0) for j in cand]) if len(cand) else np.zeros((0, 2))
                    cache[L] = (cand, cv)
                cand, cv = cache[L]
                if len(cand) == 0: continue
                u = cov[i0:i0 + L].mean(0)
                dd = (((cv - u) / sd) ** 2).sum(1); pick = cand[np.argsort(dd)[:10]]
                for j in pick: Tc += Tb[j:j + L].sum(0)
                for j in rng.choice(cand, min(10, len(cand)), replace=False): Tl += Tb[j:j + L].sum(0)
            out["%s|%s|ctrl_matched" % (v, strat)] = Tc; out["%s|%s|ctrl_len" % (v, strat)] = Tl
            out["%s|%s|covS" % (v, strat)] = cov[binmask].mean(0) if binmask.any() else np.zeros(2)
    out["all"] = Tb.sum(0); out["cov_all"] = cov.mean(0)
    return out
MODELS = ["N_base", "A_T830_f0.01", "A_T830_f0.01_adm120", "Y_T625_f0.01", "B_Y625f0.005_A830f0.005"]
def job(arg):
    m, r = arg; od = "/workspace/ghost-dna/followup/stageD/scratch/reps/" + m; os.makedirs(od, exist_ok=True)
    f = od + "/rep%04d.npz" % r
    if os.path.exists(f): return m, r, 0.0
    t = time.time(); seed = int(hashlib.md5(("D" + m).encode()).hexdigest()[:7], 16) * 10000 + r
    o = one_rep(m, seed, int(os.environ.get("NCHUNK", 16)))
    np.savez(f + ".tmp.npz", **{k.replace("|", "__"): v for k, v in o.items()}); os.replace(f + ".tmp.npz", f)
    return m, r, time.time() - t
if __name__ == "__main__":
    from multiprocessing import Pool
    R = int(sys.argv[1]); jobs = [(m, r) for r in range(R) for m in MODELS]; t0 = time.time(); n = 0
    with Pool(int(os.environ.get("NPROC", 7))) as pool:
        for m, r, el in pool.imap_unordered(job, jobs):
            n += 1
            print("%d/%d %.0fs %s rep%d %.1fs" % (n, len(jobs), time.time() - t0, m, r, el), flush=True)
    print("FINISHED", flush=True)
