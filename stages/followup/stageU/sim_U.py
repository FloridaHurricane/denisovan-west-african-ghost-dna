# Stage U simulations: TRACE-like caller proxy (stage D/F: crossing branch at 14,483 gen with span >= 25,000 gen, >= 50 kb, NEA-labelled calls dropped)
# + per-tract divergence statistics (same functions as real data). Models from stage B/F. UNTESTED-HYPOTHESIS WORK.
import sys, os, time, json, hashlib, numpy as np, msprime
sys.path.insert(0, "/workspace/ghost-dna/followup/stageF"); import sim_modelfit as F
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); import stats_U as ST
SM, DP = F.SM, F.DP
NY, NE, HY, NMOD, CH, T_FOC, SPAN, MINLEN = F.NY, F.NE, F.HY, F.NMOD, F.CH, F.T_FOC, F.SPAN, F.MINLEN
def one_chunk(S, seed):
    rng = np.random.default_rng(seed + 7)
    samples = [msprime.SampleSet(NY, population="YRI", ploidy=2), msprime.SampleSet(NE, population="CEU", ploidy=2),
               msprime.SampleSet(NE, population="CHB", ploidy=2), msprime.SampleSet(1, population=S["vpop"], time=S["vtime"], ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=S["d"], sequence_length=CH, recombination_rate=SM.RHO, random_seed=seed, record_migrations=True)
    nea_iv = [DP.merge(x) for x in DP.tag(ts, S["nea"], S["tn"] - 1e-3, S["tn"] + 1e-3, NMOD)]
    gh_iv = [DP.merge(x) for x in DP.tag(ts, S["gids"], 0, 1e12, HY)] if S["gids"] else [[] for _ in range(HY)]
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=False, random_seed=seed + 1)
    G = ts.genotype_matrix()[:, :HY].astype(np.int8); pos = ts.tables.sites.position
    k = G.sum(1); keep = (k > 0) & (k < HY); G = G[keep]; pos = pos[keep]
    tb = ts.dump_tables(); tb.migrations.clear(); tm = tb.tree_sequence().simplify(samples=list(range(NMOD)), filter_sites=True); nt = tm.tables.nodes.time
    run = [None] * NMOD; raw = [[] for _ in range(NMOD)]
    for tree in tm.trees():
        l, r_ = tree.interval; w = r_ - l; st = [tree.root]
        while st:
            u = st.pop()
            for ch in tree.children(u):
                if nt[ch] > T_FOC: st.append(ch); continue
                sp = nt[u] - nt[ch]
                if sp < SPAN: continue
                for s in tree.samples(ch):
                    R = run[s]
                    if R is not None and abs(R[1] - l) < 1e-6: R[1] = r_; R[2] += nt[u] * w; R[3] += sp * w
                    else:
                        if R is not None: raw[s].append(R)
                        run[s] = [l, r_, nt[u] * w, sp * w]
    for s in range(NMOD):
        if run[s] is not None: raw[s].append(run[s])
    nb1 = int(CH // 1000) + 1; grp = lambda s: "YRI" if s < HY else ("CEU" if s < HY + 2 * NE else "CHB")
    cnt = {g: np.zeros(nb1, int) for g in ("YRI", "CEU", "CHB")}; calls = []
    for s in range(NMOD):
        m = np.zeros(nb1, bool)
        for x, y, tsum, ssum in raw[s]:
            L = y - x
            if L < MINLEN or DP.overlap(x, y, nea_iv[s]) >= 0.5 * L: continue
            m[int(x // 1000):int(np.ceil(y / 1000))] = True
            if s < HY: calls.append((s, x, y, ssum / L, tsum / L))
        cnt[grp(s)] += m
    shared = (cnt["YRI"] >= 1) & (cnt["CEU"] >= 1) & (cnt["CHB"] >= 1); priv = (cnt["CEU"] == 0) & (cnt["CHB"] == 0) & (cnt["YRI"] >= 1)
    recs = []; ctl = []
    for s, x, y, sp, t2 in calls:
        b0, b1 = int(x // 1000), int(np.ceil(y / 1000)); fs, fp = shared[b0:b1].mean(), priv[b0:b1].mean()
        cls = 0 if fs >= 0.5 else (1 if fp >= 0.5 else 2)
        v = ST.tract_stats(pos, G, s, x, y, rng=rng)
        if v is None: continue
        tf = DP.overlap(x, y, gh_iv[s]) / (y - x) if S["gids"] else 0.0
        recs.append(np.r_[cls, v, tf, sp, t2])
    # controls: random individuals / positions with no raw call (any label) on either haplotype within the padded span
    Ls = np.array([c[2] - c[1] for c in calls]) if calls else np.array([80000.0])
    ncontrol = max(30, 2 * len(calls)); tries = 0
    while len(ctl) < ncontrol and tries < 20 * ncontrol:
        tries += 1; s = int(rng.integers(0, HY)); L = float(rng.choice(Ls)); x = float(rng.uniform(FLM := ST.FL, CH - L - ST.FL)); y = x + L
        if any((b - a) >= MINLEN and b > x and a < y for h in (s, s ^ 1) for a, b, _, _ in raw[h]): continue
        v = ST.tract_stats(pos, G, s, x, y, rng=rng)
        if v is not None: ctl.append(np.r_[3, v, 0.0, np.nan, np.nan])
    return np.array(recs).reshape(-1, 1 + len(ST.HEAD) + 3), np.array(ctl).reshape(-1, 1 + len(ST.HEAD) + 3), dict(shared_bp=float(shared.sum() * 1000), yri_called_bp=float(cnt["YRI"].sum() * 1000), nb=nb1)
def job(arg):
    model, rep, nchunk = arg; od = F.F + "../stageU/scratch/sim/" + model; os.makedirs(od, exist_ok=True); fn = od + "/rep%03d.npz" % rep
    if os.path.exists(fn): return model, rep, 0
    t0 = time.time(); S = F.setup(model); seed0 = int(hashlib.md5(("U" + model).encode()).hexdigest()[:5], 16) * 1000 + rep * 100
    A = []; C = []; sh = 0.0; yc = 0.0
    for c in range(nchunk):
        a, b, m = one_chunk(S, seed0 + c * 3); A.append(a); C.append(b); sh += m["shared_bp"]; yc += m["yri_called_bp"]
    np.savez(fn + ".tmp.npz", recs=np.vstack(A), ctl=np.vstack(C), shared_bp=sh, yri_called_bp=yc, mb=nchunk * CH / 1e6)
    os.replace(fn + ".tmp.npz", fn); return model, rep, time.time() - t0
if __name__ == "__main__":
    from multiprocessing import Pool
    models = sys.argv[1].split(","); reps = int(sys.argv[2]); nchunk = int(sys.argv[3]); jobs = [(m, r, nchunk) for r in range(reps) for m in models]
    with Pool(int(os.environ.get("NPROC", 4))) as p:
        for m, r, el in p.imap_unordered(job, jobs): print(m, r, "%.0fs" % el, flush=True)
    print("FINISHED", flush=True)
