# Stage L calibration sims (UNTESTED-HYPOTHESIS WORK): the stage I branch-direction test run on a San/Mbuti-like target sample.
# Target = 18 diploids (as real: 6 San + 12 Mbuti). Ragsdale 2023 model: the Nama deme (Khoe-San) is the target. Other models (Gravel-based stage I set): a SAN branch
# splitting from the African lineage at 260 ka (Schlebusch et al. 2017 range), Ne 14,474, symmetric migration with YRI 1e-5 per generation (rough; not fitted).
# COUS ghost admixture (300 ka, into all modern humans) predates the SAN split; G450's ghost pulse (43 ka) goes into YRI only. Seeds = md5 of "L"+model.
import sys, os, json, hashlib, numpy as np, msprime, demes
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI; import pol_I as P
F = SI.F; SM = SI.SM; OUT = "/workspace/ghost-dna/followup/stageL/scratch/sim/"; G = 29.0; NT = 18
def setup(m):
    if m in F.RAG:
        dem, g = F.rag_demog(m); return dem, "Nama", "Vindija", 50000 / G + 1e-3
    S = SI.setup(m); dem = S["d"]; dem["YRI"].initially_active = True
    dem.add_population(name="SAN", initial_size=14474, initially_active=True); dem.set_symmetric_migration_rate(["YRI", "SAN"], 1e-5)
    dem.add_population_split(time=260e3 / G, derived=["SAN"], ancestral="YRI"); dem.sort_events(); return dem, "SAN", S["vpop"], S["vtime"]
def chunk(m, seed, cr):
    dem, tp, vp, vt = setup(m)
    samples = [msprime.SampleSet(NT, population=tp, ploidy=2), msprime.SampleSet(SI.NYD, population="YRI", ploidy=2), msprime.SampleSet(SI.NNA, population="CEU", ploidy=2),
               msprime.SampleSet(SI.NNA, population="CHB", ploidy=2), msprime.SampleSet(1, population=vp, time=vt, ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SI.CH, recombination_rate=SM.RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    Gm = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); nt = 2 * NT; ny = 2 * SI.NYD; o = nt + ny
    T = Gm[:, :nt]; Yh = Gm[:, nt:o]; yri = Yh.mean(1); na = Gm[:, o:o + 4 * SI.NNA].mean(1); arch = Gm[:, o + 4 * SI.NNA:].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); arch[rng.random(len(arch)) > cr] = -1
    # YRI-defined deep windows (stage I design): where do their minor clades sit in the San/Mbuti-like sample?
    ky = Yh.sum(1); py_ = (ky > 0) & (ky < ny); PY, YH, NAY, ARY, TF = pos[py_], Yh[py_], na[py_], arch[py_], T[py_].mean(1); rows_y = []
    for a in range(0, int(SI.CH), 50000):
        w = P.best_window(PY, YH, ARY, NAY, a, a + 50000)
        if w is None: continue
        mm = (PY >= w["s0"]) & (PY < w["s0"] + P.SUB); X = YH[mm]; lab = clade_minor(X)
        fmin = X[:, lab].mean(1); fmaj = X[:, ~lab].mean(1); dg = ((fmin >= .9) & (fmaj <= .1)) | ((fmaj >= .9) & (fmin <= .1))
        md = (fmin >= .9)[dg]; y = TF[mm][dg]; w["target_minor"] = float(np.mean(np.where(md, y, 1 - y))) if dg.any() else np.nan; rows_y.append(w)
    pys = YH.mean(1); piy = float((2 * pys * (1 - pys) * ny / (ny - 1)).sum())
    k = T.sum(1); poly = (k > 0) & (k < nt); pos, T, na, arch, yri = pos[poly], T[poly], na[poly], arch[poly], yri[poly]
    p = T.mean(1); pis = float((2 * p * (1 - p) * nt / (nt - 1)).sum()); rows = []
    for a in range(0, int(SI.CH), 50000):
        w = P.best_window(pos, T, arch, na, a, a + 50000)
        if w is None: continue
        mm = (pos >= w["s0"]) & (pos < w["s0"] + P.SUB); X = T[mm]; lab = clade_minor(X)
        fmin = X[:, lab].mean(1); fmaj = X[:, ~lab].mean(1); dg = ((fmin >= .9) & (fmaj <= .1)) | ((fmaj >= .9) & (fmin <= .1))
        md = (fmin >= .9)[dg]; y = yri[mm][dg]; w["yri_minor"] = float(np.mean(np.where(md, y, 1 - y))) if dg.any() else np.nan
        w["cls"] = "X"; rows.append(w)
    return rows, pis, rows_y, piy
def clade_minor(X):
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import pdist
    lab = fcluster(linkage(pdist(X.T.astype(np.float32), "cityblock"), "average"), 2, "maxclust"); c = np.bincount(lab)[1:]; return lab == (np.argmin(c) + 1)
def job(arg):
    m, r = arg; f = OUT + "%s_%03d.json" % (m, r)
    if os.path.exists(f): return m, r, "exists"
    seed = (int(hashlib.md5(("L" + m).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    rows, pis, rows_y, piy = chunk(m, seed, 0.69)
    json.dump(dict(rows=rows, pi_sum=pis, rows_yri=rows_y, pi_sum_yri=piy, bp=SI.CH, seed=seed), open(f + ".tmp", "w")); os.replace(f + ".tmp", f); return m, r, "ok %d windows" % len(rows)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); R = int(sys.argv[1]); ML = os.environ.get("MODELS", "N_base,A1_Ragsdale2023_merger,COUS,G450").split(",")
    J = [(m, r) for r in range(R) for m in ML]; n = 0
    with Pool(int(os.environ.get("NPROC", 2))) as pool:
        for res in pool.imap_unordered(job, J): n += 1; print(n, len(J), *res, flush=True)
    print("FINISHED", flush=True)
