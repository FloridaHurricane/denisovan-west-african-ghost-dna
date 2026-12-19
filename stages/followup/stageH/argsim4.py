# Stage H4: inferred-ARG simulation test with an explicit Neanderthal (Vindija) lineage labelled from the genealogy. UNTESTED-HYPOTHESIS WORK.
# Differences from stage H3 (argsim.py): (1) the Vindija-like Neanderthal sample (2 haplotypes) is INCLUDED in tsinfer/tsdate (as a modern-time sample, because
# tsinfer needs site times for ancient samples); (2) NEA tracts are labelled the way a real pipeline can: a human haplotype segment is NEA if it coalesces with a Vindija
# haplotype more recently than T_lab generations in the (inferred, dated) tree, instead of using the simulator's true migration record. Labels: tl = true record (as H3),
# v6 / v9 / v12 / v17 = Vindija-sharing at 6,000 / 9,000 / 12,000 / 17,000 gen (human-NEA split in the models is 550 ka = 18,966 gen). (3) More span thresholds, 20 reps, 3 models incl. Ragsdale-type stem.
import sys, os, time, json, hashlib, numpy as np, msprime, tsinfer, tsdate, tskit
sys.path.insert(0, "/workspace/ghost-dna/followup/stageF"); import sim_modelfit as F
DP, SM = F.DP, F.SM
NY, NE = F.NY, F.NE; HY = F.HY; NMOD = F.NMOD; CH = F.CH; NB = F.NB; T_FOC = F.T_FOC; MINLEN = F.MINLEN
H = "/workspace/ghost-dna/followup/stageH/"
LT = {"v6": 6000, "v9": 9000, "v12": 12000, "v17": 17000}; LABS = ["tl", "v6", "v9", "v12", "v17"]
VARS = {"true": (25000, 0), "inf": (25000, 0), "sm40": (40000, 20000), "sm60": (60000, 20000), "sm90": (90000, 20000), "sm120": (120000, 20000), "sm150": (150000, 20000)}
def runs_from(tm, span_min, gap):
    nt = tm.tables.nodes.time; run = [None] * NMOD; raw = [[] for _ in range(NMOD)]
    for tree in tm.trees():
        l, r_ = tree.interval; w = r_ - l; st = list(tree.roots)
        while st:
            u = st.pop()
            for ch in tree.children(u):
                if nt[ch] > T_FOC: st.append(ch); continue
                sp = nt[u] - nt[ch]
                if sp < span_min: continue
                for s in tree.samples(ch):
                    R = run[s]
                    if R is not None and abs(R[1] - l) < 1e-6: R[1] = r_; R[2] += nt[u] * w; R[3] += sp * w
                    else:
                        if R is not None: raw[s].append(R)
                        run[s] = [l, r_, nt[u] * w, sp * w]
    for s in range(NMOD):
        if run[s] is not None: raw[s].append(run[s])
        if gap > 0 and len(raw[s]) > 1:
            mg = [list(raw[s][0])]
            for x in raw[s][1:]:
                if x[0] - mg[-1][1] <= gap: mg[-1][1] = x[1]; mg[-1][2] += x[2]; mg[-1][3] += x[3]
                else: mg.append(list(x))
            raw[s] = mg
    return raw
def finish(raw, nea_iv):
    nb1 = int(CH // 1000) + 1; cnt = {g: np.zeros(nb1, int) for g in ("YRI", "CEU", "CHB")}; t2s = np.zeros(nb1); sps = np.zeros(nb1); nall = np.zeros(nb1)
    grp = lambda s: "YRI" if s < HY else ("CEU" if s < HY + 2 * NE else "CHB")
    for s in range(NMOD):
        m = np.zeros(nb1, bool)
        for x, y, tsum, ssum in raw[s]:
            L = y - x
            if L < MINLEN or DP.overlap(x, y, nea_iv[s]) >= 0.5 * L: continue
            i0, i1 = int(x // 1000), int(np.ceil(y / 1000)); m[i0:i1] = True; t2s[i0:i1] += tsum / L; sps[i0:i1] += ssum / L; nall[i0:i1] += 1
        cnt[grp(s)] += m
    shared = (cnt["YRI"] >= 1) & (cnt["CEU"] >= 1) & (cnt["CHB"] >= 1)
    with np.errstate(invalid="ignore", divide="ignore"): t2b = t2s / nall; spb = sps / nall
    return shared, t2b, spb, cnt["YRI"]
def nea_labels(ts, vids):
    # per label: per human sample, merged intervals where the sample coalesces with a Vindija haplotype more recently than T_lab (tree-wise)
    nt = ts.tables.nodes.time; out = {k: [[] for _ in range(NMOD)] for k in LT}
    for tree in ts.trees():
        l, r_ = tree.interval
        for k, T in LT.items():
            got = set()
            for v in vids:
                u = v
                while True:
                    p = tree.parent(u)
                    if p == -1 or nt[p] >= T: break
                    u = p
                if u != v: got.update(s for s in tree.samples(u) if s < NMOD)
            for s in got:
                L = out[k][s]
                if L and abs(L[-1][1] - l) < 1e-6: L[-1][1] = r_
                else: L.append([l, r_])
    return out
def one_chunk(S, seed):
    samples = [msprime.SampleSet(NY, population="YRI", ploidy=2), msprime.SampleSet(NE, population="CEU", ploidy=2),
               msprime.SampleSet(NE, population="CHB", ploidy=2), msprime.SampleSet(1, population=S["vpop"], time=S["vtime"], ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=S["d"], sequence_length=CH, recombination_rate=SM.RHO, random_seed=seed, record_migrations=True)
    nea_tl = [DP.merge(x) for x in DP.tag(ts, S["nea"], S["tn"] - 1e-3, S["tn"] + 1e-3, NMOD)]
    gh_iv = [DP.merge(x) for x in DP.tag(ts, S["gids"], 0, 1e12, NMOD)] if S["gids"] else [[] for _ in range(NMOD)]
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    G = ts.genotype_matrix(); pos = ts.tables.sites.position; kY = G[:, :HY].sum(1); a = G[:, NMOD:].sum(1); del G
    tb = ts.dump_tables(); tb.migrations.clear(); tfull = tb.tree_sequence().simplify(samples=list(range(NMOD + 2)), filter_sites=False); thum = tfull.simplify(samples=list(range(NMOD)), filter_sites=False)
    vids = [NMOD, NMOD + 1]
    t0 = time.time(); tb2 = tfull.dump_tables(); nt_ = tb2.nodes.time; nt_[vids] = 0; tb2.nodes.time = nt_; tb2.mutations.time = np.full(tb2.mutations.num_rows, tskit.UNKNOWN_TIME); tb2.sort()
    sd = tsinfer.SampleData.from_tree_sequence(tb2.tree_sequence()); inf = tsinfer.infer(sd).simplify(keep_unary=False); t_inf = time.time() - t0
    t0 = time.time(); dated = tsdate.date(inf, mutation_rate=SM.MU); t_date = time.time() - t0; dhum = dated.simplify(samples=list(range(NMOD)), filter_sites=False)
    labT = nea_labels(tfull, vids); labI = nea_labels(dated, vids)
    labs = {"true": dict(tl=nea_tl, **{k: [DP.merge(x) for x in labT[k]] for k in LT}), "inf": dict(tl=nea_tl, **{k: [DP.merge(x) for x in labI[k]] for k in LT})}
    # label quality: bp labelled NEA, bp overlapping the true record
    lq = np.zeros((2, 4, 3))
    for ti, tname in enumerate(("true", "inf")):
        for ki, k in enumerate(LT):
            for s in range(NMOD):
                for x, y in labs[tname][k][s]: lq[ti, ki, 0] += y - x; lq[ti, ki, 1] += DP.overlap(x, y, nea_tl[s])
        lq[ti, :, 2] = sum(y - x for s in range(NMOD) for x, y in nea_tl[s])
    out = {}; raw_true = runs_from(thum, 25000, 0)
    for nm, (sp, gp) in VARS.items():
        raw = raw_true if nm == "true" else runs_from(dhum, sp, gp); L = labs["true" if nm == "true" else "inf"]
        for lab in LABS: out[nm + "_" + lab] = finish(raw, L[lab])
    nb1 = int(CH // 1000) + 1; tmask = np.zeros(nb1, bool)
    if S["gids"]:
        ct = {g: np.zeros(nb1, int) for g in ("YRI", "CEU", "CHB")}
        for s in range(NMOD): ct["YRI" if s < HY else ("CEU" if s < HY + 2 * NE else "CHB")] += DP.to_mask1k(gh_iv[s])
        tmask = (ct["YRI"] >= 1) & (ct["CEU"] >= 1) & (ct["CHB"] >= 1)
    b1k = (pos // 1000).astype(int); b10 = (pos // F.BIN).astype(int)
    yp = np.bincount(b10[(kY > 0) & (kY < HY)], minlength=NB)[:NB]; vd = np.bincount(b10[a > 0], minlength=NB)[:NB]
    ch = dict(kY=kY, a=a, b1k=b1k, b10=b10, yp=yp, vd=vd, truth=tmask, timing=np.array([t_inf, t_date]), lq=lq)
    for nm, (sh, t2b, spb, ny) in out.items(): ch["shared_" + nm] = sh; ch["t2b_" + nm] = t2b; ch["spb_" + nm] = spb; ch["ny_" + nm] = ny
    return ch
def job(arg):
    m, r = arg; od = H + "scratch/argreps4/" + m; os.makedirs(od, exist_ok=True); f = od + "/rep%04d.npz" % r
    if os.path.exists(f): return m, r, 0.0, {}
    t = time.time(); S = F.setup(F.ALIAS.get(m, m)); seed = int(hashlib.md5(("H4" + m).encode()).hexdigest()[:7], 16) * 10000 + r
    rng = np.random.default_rng(seed); chunks = [one_chunk(S, int(rng.integers(1, 2**31 - 1))) for _ in range(int(os.environ.get("NCHUNK", 16)))]
    o = {"timing": np.sum([c["timing"] for c in chunks], 0), "lq": np.sum([c["lq"] for c in chunks], 0)}; summ = {}
    for nm in VARS:
        for lab in LABS:
            key = nm + "_" + lab
            for c in chunks: c["shared"] = c["shared_" + key]; c["t2b"] = c["t2b_" + key]; c["spb"] = c["spb_" + key]; c["ny"] = c["ny_" + key]
            U = F.units_and_controls(chunks, "shared", rng); k = "S_" + key
            o[k + "_Tin"] = np.array([u["Tin"] for u in U]) if U else np.zeros((0, HY + 1, 3)); o[k + "_Tc"] = np.array([u["Tc"] for u in U]) if U else np.zeros((0, HY + 1, 3))
            o[k + "_bp"] = np.array([u["bp"] for u in U], float); o[k + "_frac"] = np.array([sum(c["shared"].sum() for c in chunks) * 1000.0 / (len(chunks) * CH)])
            if lab == "v12": summ[nm] = len(U)
    for c in chunks: c["shared"] = c["truth"]
    if S["gids"]:
        U = F.units_and_controls(chunks, "shared", rng); o["truth_Tin"] = np.array([u["Tin"] for u in U]) if U else np.zeros((0, HY + 1, 3)); o["truth_Tc"] = np.array([u["Tc"] for u in U]) if U else np.zeros((0, HY + 1, 3))
    for nm in VARS:
        for lab in LABS:
            ref = sum(c["shared_true_" + lab].sum() for c in chunks); tp = sum((c["shared_true_" + lab] & c["shared_" + nm + "_" + lab]).sum() for c in chunks)
            o["rec_%s_%s" % (nm, lab)] = np.array([tp, ref, sum(c["shared_" + nm + "_" + lab].sum() for c in chunks)])
    np.savez_compressed(f + ".tmp.npz", **o); os.replace(f + ".tmp.npz", f); return m, r, time.time() - t, summ
if __name__ == "__main__":
    from multiprocessing import Pool
    R = int(sys.argv[1]); ML = os.environ.get("MODELS", "N_base,C_A830_f0.01,A1_Ragsdale2023_merger").split(","); R0 = int(os.environ.get("REP0", 0)); jobs = [(m, r) for r in range(R0, R) for m in ML]; t0 = time.time(); n = 0
    with Pool(int(os.environ.get("NPROC", 7))) as pool:
        for m, r, el, s in pool.imap_unordered(job, jobs): n += 1; print("%d/%d %.0fs %s rep%d %.0fs units(v12) %s" % (n, len(jobs), time.time() - t0, m, r, el, s), flush=True)
    print("FINISHED", flush=True)
