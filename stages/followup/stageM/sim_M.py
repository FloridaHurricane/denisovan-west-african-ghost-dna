# Stage M (UNTESTED-HYPOTHESIS WORK): does early-modern-human -> Neanderthal gene flow reproduce the stage K "Vindija minus Denisova" inflation of the
# polarity statistic A in Africa-private windows? msprime/demes, no downloads.
# Single-source models: N_base (no ghost group), A1 (Ragsdale et al. 2023 merger with stem migration), COUS (Cousins-like ghost split 1.5 Ma, 20% at 300 ka into all modern humans).
# Gene flow: forward-time pulse from the early-modern-human (African) lineage into the Vindija/Neanderthal lineage AFTER the Denisovan split (420 ka), so the Denisovan
# does not carry it by construction. Timing 200/250/290 ka (a 300 ka tie with the COUS admixture event is avoided), size 1/3/10 %. "none" removes all human->Neanderthal flow;
# "kuhl2_100ka" is the stage B/K baseline (2% at 100 ka; Kuhlwilm et al. 2016). Denisovan: split from the Neanderthal lineage 420 ka, Ne 2,500, sampled 70 ka.
# Seeds = md5 of "M|config" (reproducible; no hash()).
import sys, os, json, hashlib, numpy as np, msprime, demes
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI; import pol_I as P
F = SI.F; SM = SI.SM; M = "/workspace/ghost-dna/followup/stageM/"; OUT = M + "scratch/sim/"
G = 29.0; T_ND, T_DS, N_D = 420e3, 70e3, 2500
def cfgs():
    out = []
    for m in ("N_base", "A1_Ragsdale2023_merger", "COUS"):
        out.append((m, "none", 0, 0.0))
        if m != "A1_Ragsdale2023_merger": out.append((m, "kuhl2_100ka", 100, 0.02))
        for t in (200, 250, 290):
            for f in (0.01, 0.03, 0.10): out.append((m, "t%d_f%d" % (t, round(f * 100)), t, f))
        out.append((m, "t250_f30", 250, 0.30))      # extreme diagnostic, far above the debated 1-10% range: shows whether the mechanism can produce the signal at all
    return out
def setup(m, t, f):
    if m in F.RAG:
        g = demes.load(F.F + "ragsdale2023_demes/demes_models/" + F.RAG[m]); d = g.asdict()
        d["demes"].append({"name": "CHB", "ancestors": ["CEU"], "start_time": 23000, "epochs": [{"end_time": 0, "start_size": 1000, "end_size": 13100}]})
        d["demes"].append({"name": "DEN", "ancestors": ["Vindija"], "start_time": T_ND, "epochs": [{"end_time": 60000, "start_size": N_D}]})
        if f > 0: d.setdefault("pulses", []).append({"sources": ["stem1E"], "dest": "Vindija", "time": float(t * 1000), "proportions": [f]})
        return msprime.Demography.from_demes(demes.Graph.fromdict(d)), "Vindija", 50000 / G + 1e-3, T_DS / G
    S = SI.setup(m); dem = S["d"]
    dem.events[:] = [e for e in dem.events if not (isinstance(e, msprime.demography.MassMigration) and e.source == "NEA" and e.dest == "YRI" and abs(e.time - 100e3 / G) < 1e-6)]
    dem["NEA"].initially_active = True; dem.add_population(name="DEN", initial_size=N_D, initially_active=True)
    dem.add_population_split(time=T_ND / G, derived=["DEN"], ancestral="NEA")
    if f > 0: dem.add_mass_migration(time=t * 1000 / G, source="NEA", dest="YRI", proportion=f)    # backward: Neanderthal lineages move to YRI = forward YRI -> Neanderthal
    dem.sort_events(); return dem, S["vpop"], S["vtime"], T_DS / G
def chunk(m, t, f, seed, cr_v=0.69, cr_d=0.65):
    dem, vp, vt, dt = setup(m, t, f)
    samples = [msprime.SampleSet(SI.NYD, population="YRI", ploidy=2), msprime.SampleSet(SI.NNA, population="CEU", ploidy=2), msprime.SampleSet(SI.NNA, population="CHB", ploidy=2),
               msprime.SampleSet(1, population=vp, time=vt, ploidy=2), msprime.SampleSet(1, population="DEN", time=dt, ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SI.CH, recombination_rate=SM.RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    Gm = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); ny = 2 * SI.NYD; o = ny + 4 * SI.NNA
    Y = Gm[:, :ny]; na = Gm[:, ny:o].mean(1); vin = Gm[:, o:o + 2].sum(1).astype(np.int8); den = Gm[:, o + 2:o + 4].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); vin[rng.random(len(vin)) > cr_v] = -1; den[rng.random(len(den)) > cr_d] = -1
    k = Y.sum(1); poly = (k > 0) & (k < ny); pos, Y, na, vin, den, k = pos[poly], Y[poly], na[poly], vin[poly], den[poly], k[poly]
    p = Y.mean(1); pis = float((2 * p * (1 - p) * ny / (ny - 1)).sum()); rows = []; cnt = np.zeros((int(SI.CH // 50000), 6))
    mid = (k >= 44) & (k <= 172); hi = k >= 173      # YRI derived frequency 20-80% / >80% (216 haplotypes)
    for wi, a in enumerate(range(0, int(SI.CH), 50000)):
        sel = (pos >= a) & (pos < a + 50000)
        for j, (arr, ok) in enumerate((((np.ones(len(pos))), np.ones(len(pos), bool)), (vin / 2.0, vin >= 1), (den / 2.0, den >= 1))):
            w_ = np.where(ok & sel, arr, 0.0); cnt[wi, 2 * j] = w_[mid].sum(); cnt[wi, 2 * j + 1] = w_[hi].sum()
        w = P.best_window(pos, Y, den, na, a, a + 50000)
        if w is None: continue
        wv = P.window(pos, Y, vin, na, w["s0"], w["s0"] + P.SUB)
        w["vin"] = {k_: wv[k_] for k_ in ("N_out", "N_in", "N_H")} if wv else None; w["den"] = {k_: w[k_] for k_ in ("N_out", "N_in", "N_H")}; w["wi"] = wi; rows.append(w)
    return rows, pis, cnt
def job(arg):
    c, r = arg; m, name, t, f = c; f_ = OUT + "%s__%s_%03d.json" % (m, name, r)
    if os.path.exists(f_): return m, name, r, "exists"
    seed = (int(hashlib.md5(("M|%s|%s" % (m, name)).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    rows, pis, cnt = chunk(m, t, f, seed)
    json.dump(dict(rows=rows, pi_sum=pis, bp=SI.CH, seed=seed, cnt=cnt.tolist()), open(f_ + ".tmp", "w")); os.replace(f_ + ".tmp", f_); return m, name, r, "ok %d windows" % len(rows)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); r0, r1 = int(sys.argv[1]), int(sys.argv[2])
    J = [(c, r) for r in range(r0, r1) for c in cfgs()]; n = 0
    with Pool(int(os.environ.get("NPROC", 2))) as pool:
        for res in pool.imap_unordered(job, J): n += 1; print(n, len(J), *res, flush=True)
    print("FINISHED", flush=True)
