# Stage I calibration simulations (UNTESTED-HYPOTHESIS WORK): same polarity script on msprime data.
# Models: N_base (stage B baseline, no ghost); A1 Ragsdale et al. 2023 merger-with-stem-migration; COUS: Cousins-like deep structure (ghost split 1.5 Ma,
# 20% admixture at 300 ka into the ancestors of all modern humans); G450: ghost split from the human lineage 450 ka (after the 550 ka Neanderthal split), 11% into YRI only at 43 ka.
import sys, os, json, hashlib, numpy as np, msprime
sys.path.insert(0, "/workspace/ghost-dna/followup/stageF"); import sim_modelfit as F
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import pol_I as P
SM = F.SM; I = "/workspace/ghost-dna/followup/stageI/"
SM.MODELS["COUS"] = {"N_anc": 18500, "ghosts": [SM.A(1.5e6, 0.2, 300e3)]}
SM.MODELS["G450"] = {"N_anc": 18500, "ghosts": [SM.Y(450e3, 0.11)]}
NYD, NNA = 108, 25; CH = 5e6
def setup(m):
    S = F.setup(m)
    if m == "G450":
        d = S["d"]; ev = [e for e in d.events if getattr(e, "derived", None) == ["G0"]]
        assert len(ev) == 1; ev[0].time = SM.gen(450e3); ev[0].ancestral = "YRI"; d.sort_events()
    return S
def chunk(m, seed, callrate):
    S = setup(m)
    samples = [msprime.SampleSet(NYD, population="YRI", ploidy=2), msprime.SampleSet(NNA, population="CEU", ploidy=2), msprime.SampleSet(NNA, population="CHB", ploidy=2),
               msprime.SampleSet(1, population=S["vpop"], time=S["vtime"], ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=S["d"], sequence_length=CH, recombination_rate=SM.RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    G = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); ny = 2 * NYD
    Y = G[:, :ny]; na = G[:, ny:ny + 4 * NNA].mean(1); arch = G[:, ny + 4 * NNA:].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); arch[rng.random(len(arch)) > callrate] = -1
    k = Y.sum(1); poly = (k > 0) & (k < ny); pos, Y, na, arch = pos[poly], Y[poly], na[poly], arch[poly]
    p = Y.mean(1); pis = float((2 * p * (1 - p) * ny / (ny - 1)).sum())
    rows = []
    for a in range(0, int(CH), 50000):
        w = P.best_window(pos, Y, arch, na, a, a + 50000)
        if w is not None: w["cls"] = "X"; w["hwe_n"] = 0; w["segdup"] = False; rows.append(w)
    return rows, pis
def job(arg):
    m, r, callrate = arg; f = I + "scratch/sim/%s_%03d.json" % (m, r)
    if os.path.exists(f): return m, r, "exists"
    seed = (int(hashlib.md5(("I" + m).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    rows, pis = chunk(m, seed, callrate); json.dump(dict(rows=rows, pi_sum=pis, bp=CH), open(f + ".tmp", "w")); os.replace(f + ".tmp", f); return m, r, "ok %d windows" % len(rows)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(I + "scratch/sim", exist_ok=True); R = int(sys.argv[1]); cr = float(sys.argv[2]); ML = os.environ.get("MODELS", "N_base,A1_Ragsdale2023_merger,COUS,G450").split(",")
    J = [(m, r, cr) for r in range(R) for m in ML]; n = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for m, r, st in pool.imap_unordered(job, J): n += 1; print(n, len(J), m, r, st, flush=True)
    print("FINISHED", flush=True)
