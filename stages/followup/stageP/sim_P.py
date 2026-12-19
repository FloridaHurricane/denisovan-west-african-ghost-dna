# Stage P (UNTESTED-HYPOTHESIS WORK): combined model = ghost-group input to the Denisovan (g2d, 350 ka) + human->Neanderthal gene flow after the Denisovan split (h2n, 250 ka),
# on a Cousins-like (COUS) and a Ragsdale 2023 (A1, merger with stem migration) baseline. msprime/demes, no downloads.
# Two window classes: Africa-private (minor-clade non-African frequency <1%, as stages I-O) and TRACE-LIKE shared: deep window with >=50% of its 1-kb bins called "ghost" in >=1 haplotype of
# each of YRI, CEU and CHB by a TRACE-like caller (PROXY, not TRACE: true genealogy of the modern samples, branch crossing 14,483 generations (420 ka) longer than 25,000 generations,
# merged segments >=50 kb; stage D). Archaic-labelling of called segments is NOT applied (needs migration records). Seeds = md5 of "P|model|config".
import sys, os, json, hashlib, numpy as np, msprime, demes, tskit
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI; import pol_I as P
F = SI.F; SM = SI.SM; PD = "/workspace/ghost-dna/followup/stageP/"; OUT = PD + "scratch/sim/"
SM.MODELS["COUS5"] = {"N_anc": 18500, "ghosts": [SM.A(1.5e6, 0.05, 300e3)]}   # same as COUS but 5% (not 20%) admixture: closer to the real TRACE-shared genome fraction
G = 29.0; T_ND, T_DS, N_D = 420e3, 70e3, 2500; T_G2D, T_H2N = 350, 250
NY, NE = SI.NYD, SI.NNA; HY = 2 * NY; NMOD = 2 * NY + 4 * NE; TT = 14483.0; MINSEG = 5e4; MINBR = 25000.0
def cfgs():
    out = []
    for m in ("COUS", "A1_Ragsdale2023_merger"):
        for fd in (0.0, 0.02, 0.05, 0.10):
            for fh in (0.0, 0.01, 0.03, 0.05): out.append((m, "d%d_h%d" % (round(fd * 100), round(fh * 100)), dict(fd=fd, fh=fh)))
        if m == "COUS": out.append((m, "kuhl2_d0", dict(fd=0.0, fh=0.0, kuhl=True))); out.append((m, "kuhl2_d5", dict(fd=0.05, fh=0.0, kuhl=True)))
    for fd in (0.0, 0.02, 0.05, 0.10):
        for fh in (0.0, 0.03): out.append(("COUS5", "d%d_h%d" % (round(fd * 100), round(fh * 100)), dict(fd=fd, fh=fh)))
    return out
def setup(m, p):
    fd, fh = p["fd"], p["fh"]
    if m in F.RAG:
        g = demes.load(F.F + "ragsdale2023_demes/demes_models/" + F.RAG[m]); d = g.asdict()
        d["demes"].append({"name": "CHB", "ancestors": ["CEU"], "start_time": 23000, "epochs": [{"end_time": 0, "start_size": 1000, "end_size": 13100}]})
        d["demes"].append({"name": "DEN", "ancestors": ["Vindija"], "start_time": T_ND, "epochs": [{"end_time": 60000, "start_size": N_D}]})
        pl = []
        if fd > 0: pl.append({"sources": ["stem2"], "dest": "DEN", "time": T_G2D * 1000.0, "proportions": [fd]})
        if fh > 0: pl.append({"sources": ["stem1E"], "dest": "Vindija", "time": T_H2N * 1000.0, "proportions": [fh]})
        if pl: d.setdefault("pulses", []).extend(pl)
        return msprime.Demography.from_demes(demes.Graph.fromdict(d)), "Vindija", 50000 / G + 1e-3
    S = SI.setup(m); dem = S["d"]
    if not p.get("kuhl"):
        dem.events[:] = [e for e in dem.events if not (isinstance(e, msprime.demography.MassMigration) and e.source == "NEA" and e.dest == "YRI" and abs(e.time - 100e3 / G) < 1e-6)]
    dem["NEA"].initially_active = True; dem.add_population(name="DEN", initial_size=N_D, initially_active=True)
    dem.add_population_split(time=T_ND / G, derived=["DEN"], ancestral="NEA")
    if fd > 0: dem.add_mass_migration(time=T_G2D * 1000 / G, source="DEN", dest="G0", proportion=fd)
    if fh > 0: dem.add_mass_migration(time=T_H2N * 1000 / G, source="NEA", dest="YRI", proportion=fh)
    dem.sort_events(); return dem, S["vpop"], S["vtime"]
def trace_like(ts_modern, MINBR=MINBR):
    """TRACE-like proxy (stage D span rule). Returns boolean 1-kb-bin array of 'shared ghost' (>=1 called haplotype in each of YRI, CEU, CHB)."""
    nb = int(SI.CH // 1000); nt = ts_modern.tables.nodes.time; start = np.full(NMOD, -1.0); end = np.full(NMOD, -1.0); cov = np.zeros((3, nb), bool)
    pop_of = np.zeros(NMOD, int); pop_of[HY:HY + 2 * NE] = 1; pop_of[HY + 2 * NE:] = 2
    def flush(s):
        if start[s] >= 0 and end[s] - start[s] >= MINSEG: cov[pop_of[s], int(start[s] // 1000):int(np.ceil(end[s] / 1000))] = True
    for tree in ts_modern.trees():
        l, r_ = tree.interval; par = tree.parent_array[:-1] if False else tree.parent_array
        has = par >= 0; idx = np.nonzero(has)[0]; pt = nt[par[idx]]; ct = nt[idx]
        c = idx[(ct <= TT) & (pt > TT) & (pt - ct >= MINBR)]
        for u in c:
            for s in tree.samples(int(u)):
                if end[s] == l: end[s] = r_
                else: flush(s); start[s] = l; end[s] = r_
    for s in range(NMOD): flush(s)
    return cov[0] & cov[1] & cov[2]
def chunk(m, p, seed, cr_v=0.69, cr_d=0.65):
    dem, vp, vt = setup(m, p); dt = T_DS / G
    samples = [msprime.SampleSet(NY, population="YRI", ploidy=2), msprime.SampleSet(NE, population="CEU", ploidy=2), msprime.SampleSet(NE, population="CHB", ploidy=2),
               msprime.SampleSet(1, population=vp, time=vt, ploidy=2), msprime.SampleSet(1, population="DEN", time=dt, ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SI.CH, recombination_rate=SM.RHO, random_seed=seed)
    tm = ts.simplify(samples=list(range(NMOD)), filter_sites=False); shared = trace_like(tm); shared37 = trace_like(tm, 37500.0); shared45 = trace_like(tm, 45000.0); del tm
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    Gm = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); ny = 2 * NY; o = ny + 4 * NE
    Y = Gm[:, :ny]; na = Gm[:, ny:o].mean(1); vin = Gm[:, o:o + 2].sum(1).astype(np.int8); den = Gm[:, o + 2:o + 4].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); vin[rng.random(len(vin)) > cr_v] = -1; den[rng.random(len(den)) > cr_d] = -1
    k = Y.sum(1); poly = (k > 0) & (k < ny); pos, Y, na, vin, den = pos[poly], Y[poly], na[poly], vin[poly], den[poly]
    p_ = Y.mean(1); pis = float((2 * p_ * (1 - p_) * ny / (ny - 1)).sum()); rows = []
    for wi, a in enumerate(range(0, int(SI.CH), 50000)):
        w = P.best_window(pos, Y, den, na, a, a + 50000)
        if w is None: continue
        wv = P.window(pos, Y, vin, na, w["s0"], w["s0"] + P.SUB)
        w["vin"] = {k_: wv[k_] for k_ in ("N_out", "N_in", "N_H")} if wv else None; w["den"] = {k_: w[k_] for k_ in ("N_out", "N_in", "N_H")}; w["wi"] = wi
        b0 = int(w["s0"] // 1000); w["trace_frac"] = float(shared[b0:b0 + 10].mean()); w["trace_frac37"] = float(shared37[b0:b0 + 10].mean()); w["trace_frac45"] = float(shared45[b0:b0 + 10].mean()); rows.append(w)
    return rows, pis, [float(shared.mean()), float(shared37.mean()), float(shared45.mean())]
def job(arg):
    c, r = arg; m, name, p = c; f_ = OUT + "%s__%s_%03d.json" % (m, name, r)
    if os.path.exists(f_): return m, name, r, "exists"
    seed = (int(hashlib.md5(("P|%s|%s" % (m, name)).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    try: rows, pis, sf = chunk(m, p, seed)
    except Exception as e: return m, name, r, "ERR " + repr(e)[:200]
    json.dump(dict(rows=rows, pi_sum=pis, bp=SI.CH, seed=seed, shared_frac=sf), open(f_ + ".tmp", "w")); os.replace(f_ + ".tmp", f_); return m, name, r, "ok %d windows, shared %s" % (len(rows), ["%.4f" % x for x in sf])
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); r0, r1 = int(sys.argv[1]), int(sys.argv[2]); only = sys.argv[3] if len(sys.argv) > 3 else None
    J = [(c, r) for r in range(r0, r1) for c in cfgs() if only is None or only in c[1] or only in c[0]]; n = 0; bad = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for res in pool.imap_unordered(job, J):
            n += 1; print(n, len(J), *res, flush=True)
            if res[3].startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
