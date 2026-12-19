# Stage K calibration sims (UNTESTED-HYPOTHESIS WORK): stage I models + an Altai-Denisovan-like sample.
# Denisovan branch: splits from the Neanderthal lineage at 420 ka (Pruefer et al. 2017 range ~390-440 ka), Ne 2,500, sampled at 70 ka (Meyer 2012; Douka 2019 age range).
# In the non-Ragsdale models the Neanderthal lineage carries 2% early-modern-human gene flow at 100 ka (Kuhlwilm 2016); the Denisovan branch does not, by construction.
# Seeds: md5 of the model name (reproducible; not Python hash()).
import sys, os, json, hashlib, numpy as np, msprime, demes
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI; import pol_I as P
F = SI.F; SM = SI.SM; K = "/workspace/ghost-dna/followup/stageK/"; OUT = K + "scratch/sim/"
G = 29.0; T_ND, T_DS, N_D = 420e3, 70e3, 2500
def setup(m):
    if m in F.RAG:
        g = demes.load(F.F + "ragsdale2023_demes/demes_models/" + F.RAG[m]); d = g.asdict()
        d["demes"].append({"name": "CHB", "ancestors": ["CEU"], "start_time": 23000, "epochs": [{"end_time": 0, "start_size": 1000, "end_size": 13100}]})
        d["demes"].append({"name": "DEN", "ancestors": ["Vindija"], "start_time": T_ND, "epochs": [{"end_time": 60000, "start_size": N_D}]})
        dem = msprime.Demography.from_demes(demes.Graph.fromdict(d)); return dem, "Vindija", 50000 / G + 1e-3, T_DS / G
    S = SI.setup(m); dem = S["d"]; dem["NEA"].initially_active = True; dem.add_population(name="DEN", initial_size=N_D, initially_active=True)
    dem.add_population_split(time=T_ND / G, derived=["DEN"], ancestral="NEA"); dem.sort_events(); return dem, S["vpop"], S["vtime"], T_DS / G
def chunk(m, seed, cr_v, cr_d):
    dem, vp, vt, dt = setup(m)
    samples = [msprime.SampleSet(SI.NYD, population="YRI", ploidy=2), msprime.SampleSet(SI.NNA, population="CEU", ploidy=2), msprime.SampleSet(SI.NNA, population="CHB", ploidy=2),
               msprime.SampleSet(1, population=vp, time=vt, ploidy=2), msprime.SampleSet(1, population="DEN", time=dt, ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SI.CH, recombination_rate=SM.RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    Gm = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); ny = 2 * SI.NYD; o = ny + 4 * SI.NNA
    Y = Gm[:, :ny]; na = Gm[:, ny:o].mean(1); vin = Gm[:, o:o + 2].sum(1).astype(np.int8); den = Gm[:, o + 2:o + 4].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); vin[rng.random(len(vin)) > cr_v] = -1; den[rng.random(len(den)) > cr_d] = -1
    k = Y.sum(1); poly = (k > 0) & (k < ny); pos, Y, na, vin, den = pos[poly], Y[poly], na[poly], vin[poly], den[poly]
    p = Y.mean(1); pis = float((2 * p * (1 - p) * ny / (ny - 1)).sum()); rows = []
    for a in range(0, int(SI.CH), 50000):
        w = P.best_window(pos, Y, den, na, a, a + 50000)
        if w is None: continue
        wv = P.window(pos, Y, vin, na, w["s0"], w["s0"] + P.SUB)
        w["cls"] = "X"; w["vin"] = {k_: wv[k_] for k_ in ("N_out", "N_in", "N_H")} if wv else None; rows.append(w)
    return rows, pis
def job(arg):
    m, r = arg; f = OUT + "%s_%03d.json" % (m, r)
    if os.path.exists(f): return m, r, "exists"
    seed = (int(hashlib.md5(("K" + m).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    rows, pis = chunk(m, seed, 0.69, float(os.environ.get("DEN_CR", 0.65)))
    json.dump(dict(rows=rows, pi_sum=pis, bp=SI.CH, seed=seed), open(f + ".tmp", "w")); os.replace(f + ".tmp", f); return m, r, "ok %d windows" % len(rows)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); R = int(sys.argv[1]); ML = os.environ.get("MODELS", "N_base,A1_Ragsdale2023_merger,COUS,G450").split(",")
    J = [(m, r) for r in range(R) for m in ML]; n = 0; bad = 0
    with Pool(int(os.environ.get("NPROC", 2))) as pool:
        for res in pool.imap_unordered(job, J): n += 1; print(n, len(J), *res, flush=True)
    print("FINISHED", flush=True)
