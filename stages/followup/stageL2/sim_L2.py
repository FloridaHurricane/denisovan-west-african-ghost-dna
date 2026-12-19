# Stage L2 calibration sims (UNTESTED-HYPOTHESIS WORK): San/Mbuti-like target (18 diploids), Vindija-like AND Denisovan-like archaic samples, stage I's 4 models
# (incl. the 2% human->Neanderthal flow at 100 ka of the stage B/K baseline for the Gravel-based models). Seeds = md5("L2|model") (reproducible).
import sys, os, json, hashlib, numpy as np, msprime, demes
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI; import pol_I as P
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); from lib_L2 import clade_minor
F = SI.F; SM = SI.SM; OUT = "/workspace/ghost-dna/followup/stageL2/scratch/sim/"; G = 29.0; NT = 18; T_ND, T_DS, N_D = 420e3, 70e3, 2500
def setup(m):
    if m in F.RAG:
        g = demes.load(F.F + "ragsdale2023_demes/demes_models/" + F.RAG[m]); d = g.asdict()
        d["demes"].append({"name": "CHB", "ancestors": ["CEU"], "start_time": 23000, "epochs": [{"end_time": 0, "start_size": 1000, "end_size": 13100}]})
        d["demes"].append({"name": "DEN", "ancestors": ["Vindija"], "start_time": T_ND, "epochs": [{"end_time": 60000, "start_size": N_D}]})
        return msprime.Demography.from_demes(demes.Graph.fromdict(d)), "Nama", "Vindija", 50000 / G + 1e-3
    S = SI.setup(m); dem = S["d"]; dem["YRI"].initially_active = True; dem["NEA"].initially_active = True
    dem.add_population(name="DEN", initial_size=N_D, initially_active=True); dem.add_population_split(time=T_ND / G, derived=["DEN"], ancestral="NEA")
    dem.add_population(name="SAN", initial_size=14474, initially_active=True); dem.set_symmetric_migration_rate(["YRI", "SAN"], 1e-5)
    dem.add_population_split(time=260e3 / G, derived=["SAN"], ancestral="YRI"); dem.sort_events(); return dem, "SAN", S["vpop"], S["vtime"]
def chunk(m, seed, cr_v=0.69, cr_d=0.65):
    dem, tp, vp, vt = setup(m)
    samples = [msprime.SampleSet(NT, population=tp, ploidy=2), msprime.SampleSet(SI.NYD, population="YRI", ploidy=2), msprime.SampleSet(SI.NNA, population="CEU", ploidy=2),
               msprime.SampleSet(SI.NNA, population="CHB", ploidy=2), msprime.SampleSet(1, population=vp, time=vt, ploidy=2), msprime.SampleSet(1, population="DEN", time=T_DS / G, ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SI.CH, recombination_rate=SM.RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    Gm = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); nt = 2 * NT; ny = 2 * SI.NYD; o = nt + ny; ob = o + 4 * SI.NNA
    T = Gm[:, :nt]; yri = Gm[:, nt:o].mean(1); na = Gm[:, o:ob].mean(1); vin = Gm[:, ob:ob + 2].sum(1).astype(np.int8); den = Gm[:, ob + 2:ob + 4].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); vin[rng.random(len(vin)) > cr_v] = -1; den[rng.random(len(den)) > cr_d] = -1
    k = T.sum(1); poly = (k > 0) & (k < nt); pos, T, na, vin, den, yri = pos[poly], T[poly], na[poly], vin[poly], den[poly], yri[poly]
    p = T.mean(1); pis = float((2 * p * (1 - p) * nt / (nt - 1)).sum()); rows = []
    for a in range(0, int(SI.CH), 50000):
        w = P.best_window(pos, T, den, na, a, a + 50000)
        if w is None: continue
        wv = P.window(pos, T, vin, na, w["s0"], w["s0"] + P.SUB); mm = (pos >= w["s0"]) & (pos < w["s0"] + P.SUB); X = T[mm]; lab = clade_minor(X)
        fmin = X[:, lab].mean(1); fmaj = X[:, ~lab].mean(1); dg = ((fmin >= .9) & (fmaj <= .1)) | ((fmaj >= .9) & (fmin <= .1)); md = (fmin >= .9)[dg]; y = yri[mm][dg]
        w["yri_minor"] = float(np.mean(np.where(md, y, 1 - y))) if dg.any() else float("nan")
        w["vin"] = {k_: wv[k_] for k_ in ("N_out", "N_in", "N_H")} if wv else None; w["den"] = {k_: w[k_] for k_ in ("N_out", "N_in", "N_H")}; w["cls"] = "X"; rows.append(w)
    return rows, pis
def job(arg):
    m, r = arg; f = OUT + "%s_%03d.json" % (m, r)
    if os.path.exists(f): return m, r, "exists"
    seed = (int(hashlib.md5(("L2|" + m).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    rows, pis = chunk(m, seed); json.dump(dict(rows=rows, pi_sum=pis, bp=SI.CH, seed=seed), open(f + ".tmp", "w")); os.replace(f + ".tmp", f); return m, r, "ok %d windows" % len(rows)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); R = int(sys.argv[1]); ML = os.environ.get("MODELS", "N_base,A1_Ragsdale2023_merger,COUS,G450").split(",")
    J = [(m, r) for r in range(R) for m in ML]; n = 0
    with Pool(int(os.environ.get("NPROC", 2))) as pool:
        for res in pool.imap_unordered(job, J): n += 1; print(n, len(J), *res, flush=True)
    print("FINISHED", flush=True)
