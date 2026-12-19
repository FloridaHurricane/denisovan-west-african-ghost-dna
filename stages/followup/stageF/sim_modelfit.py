# Stage F: head-to-head model fit of the NEGATIVE shared-tract gap. UNTESTED-HYPOTHESIS WORK.
# Reuses the stage D TRACE-like caller (../stageD/sim_trace_proxy.py: branch crossing t=14,483 gen with length >= 25,000 gen,
# segments >= 50 kb, NEA-labelled if >=50% overlaps a true Neanderthal tract, shared = >=1 called haplotype in each of YRI, CEU, CHB)
# and the stage B/D matched-control contrast. New: per shared unit we keep the mean upper-end time (t2, "old") and mean
# length (span, TRACE-emission "confidence" proxy) of the called crossing branches, so strata can be compared with stage E.
import sys, os, time, json, hashlib, numpy as np, msprime, demes
sys.path.insert(0, "/workspace/ghost-dna/followup/stageB"); import sim_masked as SM
sys.path.insert(0, "/workspace/ghost-dna/followup/stageD"); import sim_trace_proxy as DP
F = "/workspace/ghost-dna/followup/stageF/"
NY, NE = 50, 25; HY = 2 * NY; NMOD = 2 * NY + 4 * NE; BIN = 10000; CH = 5e6; NB = int(CH // BIN); T_FOC = 14483; SPAN = 25000; MINLEN = 5e4
SM.MODELS["B2_DS2020_f0.11"] = {"N_anc": 18500, "ghosts": [SM.Y(625e3, 0.11)]}
SM.MODELS["D2_A830f0.01_Y625f0.11"] = {"N_anc": 18500, "ghosts": [SM.Y(625e3, 0.11), SM.A(830e3, 0.01)]}
SM.MODELS["D3_A830f0.005_Y625f0.2"] = {"N_anc": 18500, "ghosts": [SM.Y(625e3, 0.2), SM.A(830e3, 0.005)]}
SM.MODELS["D4_A830f0.0025_Y625f0.11"] = {"N_anc": 18500, "ghosts": [SM.Y(625e3, 0.11), SM.A(830e3, 0.0025)]}
SM.MODELS["C2_A830_f0.005"] = {"N_anc": 18500, "ghosts": [SM.A(830e3, 0.005)]}
RAG = {"A1_Ragsdale2023_merger": "validation_models/YRI_CEU/merger_with_stem_migration.yaml", "A2_Ragsdale2023_contmig": "validation_models/YRI_CEU/continuous_migration.yaml"}
def rag_demog(name):
    g = demes.load(F + "ragsdale2023_demes/demes_models/" + RAG[name]); d = g.asdict()
    # added for the shared-set definition (CEU/CHB split as in Gravel 2011, 23 ka); not part of the published model
    d["demes"].append({"name": "CHB", "ancestors": ["CEU"], "start_time": 23000, "epochs": [{"end_time": 0, "start_size": 1000, "end_size": 13100}]})
    g2 = demes.Graph.fromdict(d); return msprime.Demography.from_demes(g2), g2
def setup(model):
    if model in RAG:
        dem, g = rag_demog(model); return dict(d=dem, gids=[], nea=[dem["NI"].id], tn=45000 / 29.0, vpop="Vindija", vtime=50000 / 29.0 + 1e-3)
    p = SM.MODELS[model]; dem = SM.demography(p)
    return dict(d=dem, gids=[dem["G%d" % i].id for i in range(len(p["ghosts"]))], nea=[dem["NEA"].id], tn=min(SM.gen(50e3), 51e3 / 25 - 1), vpop="NEA", vtime=SM.gen(50e3))
def one_chunk(S, seed):
    samples = [msprime.SampleSet(NY, population="YRI", ploidy=2), msprime.SampleSet(NE, population="CEU", ploidy=2),
               msprime.SampleSet(NE, population="CHB", ploidy=2), msprime.SampleSet(1, population=S["vpop"], time=S["vtime"], ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=S["d"], sequence_length=CH, recombination_rate=SM.RHO, random_seed=seed, record_migrations=True)
    nea_iv = [DP.merge(x) for x in DP.tag(ts, S["nea"], S["tn"] - 1e-3, S["tn"] + 1e-3, NMOD)]
    gh_iv = [DP.merge(x) for x in DP.tag(ts, S["gids"], 0, 1e12, NMOD)] if S["gids"] else [[] for _ in range(NMOD)]
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=False, random_seed=seed + 1)
    G = ts.genotype_matrix(); pos = ts.tables.sites.position; kY = G[:, :HY].sum(1); a = G[:, NMOD:].sum(1); del G
    tb = ts.dump_tables(); tb.migrations.clear(); tm = tb.tree_sequence().simplify(samples=list(range(NMOD)), filter_sites=True); nt = tm.tables.nodes.time
    run = [None] * NMOD; raw = [[] for _ in range(NMOD)]   # [l, r, sum(t2*len), sum(span*len)]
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
    nb1 = int(CH // 1000) + 1
    cnt = {g: np.zeros(nb1, int) for g in ("YRI", "CEU", "CHB")}; t2s = np.zeros(nb1); sps = np.zeros(nb1); nall = np.zeros(nb1)
    grp = lambda s: "YRI" if s < HY else ("CEU" if s < HY + 2 * NE else "CHB")
    for s in range(NMOD):
        m = np.zeros(nb1, bool)
        for x, y, tsum, ssum in raw[s]:
            L = y - x
            if L < MINLEN or DP.overlap(x, y, nea_iv[s]) >= 0.5 * L: continue
            i0, i1 = int(x // 1000), int(np.ceil(y / 1000)); m[i0:i1] = True; t2s[i0:i1] += tsum / L; sps[i0:i1] += ssum / L; nall[i0:i1] += 1
        cnt[grp(s)] += m
    shared = (cnt["YRI"] >= 1) & (cnt["CEU"] >= 1) & (cnt["CHB"] >= 1)
    tmask = np.zeros(nb1, bool)
    if S["gids"]:
        ct = {g: np.zeros(nb1, int) for g in cnt}
        for s in range(NMOD): ct[grp(s)] += DP.to_mask1k(gh_iv[s])
        tmask = (ct["YRI"] >= 1) & (ct["CEU"] >= 1) & (ct["CHB"] >= 1)
    b1k = (pos // 1000).astype(int); b10 = (pos // BIN).astype(int)
    yp = np.bincount(b10[(kY > 0) & (kY < HY)], minlength=NB)[:NB]; vd = np.bincount(b10[a > 0], minlength=NB)[:NB]
    with np.errstate(invalid="ignore", divide="ignore"): t2b = t2s / nall; spb = sps / nall
    return dict(kY=kY, a=a, b1k=b1k, b10=b10, yp=yp, vd=vd, shared=shared, truth=tmask, t2b=t2b, spb=spb, ny=cnt["YRI"])
def T_of(k, a): T = np.zeros((HY + 1, 3)); np.add.at(T, (k, a), 1); return T
def units_and_controls(chunks, key, rng):
    nch = len(chunks); YP = np.concatenate([c["yp"] for c in chunks]).astype(float); VD = np.concatenate([c["vd"] for c in chunks]).astype(float)
    cov = np.stack([YP, VD], 1); sd = cov.std(0) + 1e-9
    Tb = np.zeros((nch * NB, HY + 1, 3))
    for ci, c in enumerate(chunks): np.add.at(Tb, (ci * NB + np.minimum(c["b10"], NB - 1), c["kY"], c["a"]), 1)
    binmask = np.zeros(nch * NB, bool)
    for ci, c in enumerate(chunks): binmask[ci * NB:(ci + 1) * NB] = c[key][:-1].reshape(NB, 10).any(1)
    near = binmask | np.r_[binmask[1:], False] | np.r_[False, binmask[:-1]]; pool = ~near; csp = np.r_[0, np.cumsum(pool)]; n = len(binmask)
    units = []; i = 0
    while i < n:
        if binmask[i]:
            j = i
            while j + 1 < n and binmask[j + 1] and (j + 1) % NB != 0: j += 1
            units.append((i, j - i + 1)); i = j + 1
        else: i += 1
    cache = {}; out = []
    for i0, L in units:
        ci = i0 // NB; c = chunks[ci]; b0 = (i0 % NB) * 10; m1 = np.zeros(len(c[key]), bool); m1[b0:b0 + 10 * L] = c[key][b0:b0 + 10 * L]
        sel = m1[np.minimum(c["b1k"], len(m1) - 1)]; Tin = T_of(c["kY"][sel], c["a"][sel])
        with np.errstate(invalid="ignore"): t2 = np.nanmean(c["t2b"][m1]) if key == "shared" else np.nan; sp = np.nanmean(c["spb"][m1]) if key == "shared" else np.nan
        if L not in cache:
            idx = np.arange(n - L + 1); ok = (csp[idx + L] - csp[idx] == L) & ((idx % NB) + L <= NB); cand = idx[ok]
            cache[L] = (cand, np.array([cov[j:j + L].mean(0) for j in cand]) if len(cand) else np.zeros((0, 2)))
        cand, cv = cache[L]
        if len(cand) == 0: continue
        u = cov[i0:i0 + L].mean(0); pick = cand[np.argsort((((cv - u) / sd) ** 2).sum(1))[:10]]
        Tc = sum(Tb[j:j + L].sum(0) for j in pick)
        out.append(dict(Tin=Tin, Tc=Tc, bp=float(m1.sum() * 1000), t2=t2, sp=sp, fmaxY=int(c["ny"][m1].max()) if m1.any() else 0))
    return out
MODELS = ["A1_Ragsdale2023_merger", "A2_Ragsdale2023_contmig", "B1_Y625_f0.01", "B2_DS2020_f0.11", "C_A830_f0.01", "D1_A830f0.005_Y625f0.005", "D2_A830f0.01_Y625f0.11", "N_base"]
ALIAS = {"B1_Y625_f0.01": "Y_T625_f0.01", "C_A830_f0.01": "A_T830_f0.01", "D1_A830f0.005_Y625f0.005": "B_Y625f0.005_A830f0.005"}
def job(arg):
    m, r = arg; od = F + "scratch/reps/" + m; os.makedirs(od, exist_ok=True); f = od + "/rep%04d.npz" % r
    if os.path.exists(f): return m, r, 0.0, -1
    t = time.time(); S = setup(ALIAS.get(m, m)); seed = int(hashlib.md5(("F" + m).encode()).hexdigest()[:7], 16) * 10000 + r
    rng = np.random.default_rng(seed); chunks = [one_chunk(S, int(rng.integers(1, 2**31 - 1))) for _ in range(int(os.environ.get("NCHUNK", 16)))]
    o = {}
    for key in ("shared", "truth"):
        U = units_and_controls(chunks, key, rng)
        o[key + "_Tin"] = np.array([u["Tin"] for u in U]) if U else np.zeros((0, HY + 1, 3)); o[key + "_Tc"] = np.array([u["Tc"] for u in U]) if U else np.zeros((0, HY + 1, 3))
        for k in ("bp", "t2", "sp", "fmaxY"): o[key + "_" + k] = np.array([u[k] for u in U], float)
    np.savez_compressed(f + ".tmp.npz", **o); os.replace(f + ".tmp.npz", f); return m, r, time.time() - t, len(o["shared_bp"])
if __name__ == "__main__":
    from multiprocessing import Pool
    R = int(sys.argv[1]); ML = os.environ.get("MODELS", ",".join(MODELS)).split(","); R0 = int(os.environ.get("REP0", 0)); jobs = [(m, r) for r in range(R0, R) for m in ML]; t0 = time.time(); n = 0
    with Pool(int(os.environ.get("NPROC", 7))) as pool:
        for m, r, el, nu in pool.imap_unordered(job, jobs):
            n += 1; print("%d/%d %.0fs %s rep%d %.1fs units %d" % (n, len(jobs), time.time() - t0, m, r, el, nu), flush=True)
    print("FINISHED", flush=True)
