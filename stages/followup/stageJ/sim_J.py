# Stage J calibration (UNTESTED-HYPOTHESIS WORK): identical hmmix pipeline on msprime data under the 4 stage I models.
import sys, os, json, numpy as np, msprime
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI
sys.path.insert(0, "/workspace/ghost-dna/followup/stageJ"); import lib_J as LJ
DP = SI.F.DP; SM = SI.SM; J = "/workspace/ghost-dna/followup/stageJ/"; SC = J + "scratch/simJ/"; NT, NO, CH, NCH = 10, 50, 5e6, int(os.environ.get("NCH", 12))
MODELS = ["N_base", "A1_Ragsdale2023_merger", "COUS", "G450"]
def sim_model(m):
    f = SC + m + ".npz"
    if os.path.exists(f): return m, "exists"
    S = SI.setup(m); rng = np.random.default_rng(abs(hash(m)) % 2**31); out = {}
    for c in range(NCH):
        samples = [msprime.SampleSet(NT, population="YRI", ploidy=2), msprime.SampleSet(NO, population="CEU", ploidy=2), msprime.SampleSet(NO, population="CHB", ploidy=2),
                   msprime.SampleSet(1, population=S["vpop"], time=S["vtime"], ploidy=2)]
        ts = msprime.sim_ancestry(samples=samples, demography=S["d"], sequence_length=CH, recombination_rate=SM.RHO, random_seed=int(rng.integers(1, 2**31 - 1)), record_migrations=True)
        gh = [DP.merge(x) for x in DP.tag(ts, S["gids"], 0, 1e12, 2 * NT)] if S["gids"] else [[] for _ in range(2 * NT)]
        ne = [DP.merge(x) for x in DP.tag(ts, S["nea"], 0, 1e12, 2 * NT)]
        ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=int(rng.integers(1, 2**31 - 1)))
        G = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); T = G[:, :2 * NT]; o = G[:, 2 * NT:2 * NT + 4 * NO].any(1); v = G[:, 2 * NT + 4 * NO:].sum(1)
        keep = T.any(1) | o
        out["chr%d_pos" % (c + 1)] = pos[keep]; out["chr%d_T" % (c + 1)] = T[keep].astype(np.uint8); out["chr%d_out" % (c + 1)] = o[keep]; out["chr%d_vin" % (c + 1)] = v[keep].astype(np.int8)
        out["chr%d_ghost" % (c + 1)] = np.array(json.dumps(gh)); out["chr%d_nea" % (c + 1)] = np.array(json.dumps(ne))
    np.savez_compressed(f, **out); return m, "ok"
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(SC, exist_ok=True)
    with Pool(4) as pool:
        for m, st in pool.imap_unordered(sim_model, MODELS): print(m, st, flush=True)
    for m in MODELS:
        Z = np.load(SC + m + ".npz"); data = {}
        for c in range(NCH):
            k = "chr%d" % (c + 1); n = len(Z[k + "_pos"])
            data[k] = dict(pos=Z[k + "_pos"], T=Z[k + "_T"], out=Z[k + "_out"], anc=np.full(n, "A"), der=np.full(n, "G"), callable=np.ones(int(CH // 1000), bool))
        od = SC + "hm_" + m
        if not os.path.exists(od + "/dec_%02d.hap2.txt" % (NT - 1)): LJ.write_inputs(od, data, NT); print(m, LJ.run_hmmix(od, NT, 4), flush=True)
        seg, par = LJ.segments(od, NT); json.dump(dict(segments=seg, params=par), open(SC + "seg_" + m + ".json", "w")); print(m, "segments", len(seg), flush=True)
    print("FINISHED", flush=True)
