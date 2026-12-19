# Checkpoint 3 simulator. UNTESTED HYPOTHESIS work: compares no-ghost vs ghost demographic models
# against the observed YRI CSFS conditioned on a Vindija-derived allele (projected to 50 individuals).
# Each replicate = NCHUNK x CHUNK bp (default 16 x 5 Mb = 80 Mb, matching our ~79.75 Mb of data).
# Output per replicate: joint table T[k, a] of segregating sites, k = derived count in 100 YRI chromosomes (0..100),
# a = derived count in the 2 Vindija-like chromosomes (0..2). Saved as .npy so runs are checkpointed.
import msprime, numpy as np, sys, os, time, json, hashlib
G_ARCH = 29.0   # years per generation for archaic-event dates (D&S convolve 25-33 y; 29 = midpoint)
MU = 1.25e-8; RHO = 1.0e-8
NYRI = 50       # diploid YRI = 100 chromosomes (simulating 50 directly equals hypergeometric projection)

def gen(years): return years / G_ARCH

def demography(model, p):
    d = msprime.Demography()
    # Gravel et al. 2011 (PNAS 108:11983) out-of-Africa model, times in generations (25 y/gen in that paper)
    N_A, N_AF, N_B, N_EU0, N_AS0 = 7310, 14474, 1861, 1032, 554
    r_EU, r_AS = 0.0038, 0.0048
    T_AF, T_B, T_EUAS = 148e3/25, 51e3/25, 23e3/25
    N_EU = N_EU0 * np.exp(r_EU * T_EUAS); N_AS = N_AS0 * np.exp(r_AS * T_EUAS)
    d.add_population(name="YRI", initial_size=N_AF, initially_active=True)
    d.add_population(name="CEU", initial_size=N_EU, growth_rate=r_EU)
    d.add_population(name="CHB", initial_size=N_AS, growth_rate=r_AS)
    d.add_population(name="B", initial_size=N_B)
    d.add_population(name="NEA", initial_size=p.get("N_NEA", 3000))
    d.add_population(name="ANC", initial_size=p.get("N_anc", N_A))          # modern human + Neanderthal ancestor (constant size)
    d.set_symmetric_migration_rate(["YRI","CEU"], 2.5e-5)
    d.set_symmetric_migration_rate(["YRI","CHB"], 0.78e-5)
    d.set_symmetric_migration_rate(["CEU","CHB"], 3.11e-5)
    if model.startswith("ghost"):
        d.add_population(name="GHOST", initial_size=p["N_G"])
    if model.startswith("struct"):
        d.add_population(name="STR", initial_size=N_AF)
        d.set_symmetric_migration_rate(["YRI","STR"], p["m"])
    T_split_NS = gen(550e3)
    # backward-time events
    d.add_population_parameters_change(time=T_EUAS, population="CEU", growth_rate=0)
    d.add_population_parameters_change(time=T_EUAS, population="CHB", growth_rate=0)
    d.add_population_split(time=T_EUAS, derived=["CEU","CHB"], ancestral="B")
    d.add_symmetric_migration_rate_change(time=T_EUAS, populations=["YRI","B"], rate=15e-5)
    # Neanderthal pulse into the ancestor of non-Africans (~2.5% at ~50 ka; Pruefer 2017 / Green 2010 order of magnitude)
    d.add_mass_migration(time=min(gen(50e3), T_B - 1), source="B", dest="NEA", proportion=p.get("f_nea", 0.025))
    d.add_population_split(time=T_B, derived=["B"], ancestral="YRI")
    if model.startswith("ghost"):
        d.add_mass_migration(time=gen(p["T_adm"]), source="YRI", dest="GHOST", proportion=p["f"])
    d.add_population_parameters_change(time=T_AF, population="YRI", initial_size=p.get("N_mod", N_A))
    # early modern human gene flow into Neanderthals (Kuhlwilm 2016; ~2% at ~100 ka)
    d.add_mass_migration(time=gen(100e3), source="NEA", dest="YRI", proportion=p.get("f_emh", 0.02))
    if model.startswith("struct"):
        d.add_population_split(time=gen(p["T_s"]), derived=["STR"], ancestral="YRI")
    d.add_population_split(time=T_split_NS, derived=["YRI","NEA"], ancestral="ANC")
    if model.startswith("ghost"):
        Tg = gen(p["T_g"])
        if Tg <= T_split_NS: Tg = T_split_NS + 1      # trifurcation variant
        d.add_population_split(time=Tg, derived=["GHOST"], ancestral="ANC")
    d.sort_events()
    return d

def one_rep(model, p, seed, nchunk, chunk):
    d = demography(model, p)
    samples = [msprime.SampleSet(NYRI, population="YRI", time=0, ploidy=2),
               msprime.SampleSet(1, population="NEA", time=gen(50e3), ploidy=2)]   # Vindija ~50 ka
    T = np.zeros((101, 3), np.int64)
    rng = np.random.default_rng(seed)
    for c in range(nchunk):
        s = int(rng.integers(1, 2**31-1))
        ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=chunk,
                                  recombination_rate=RHO, random_seed=s)
        ts = msprime.sim_mutations(ts, rate=MU, model=msprime.BinaryMutationModel(),
                                   discrete_genome=False, random_seed=s+1)
        G = ts.genotype_matrix()          # sites x 102, 0/1 (1 = derived)
        k = G[:, :2*NYRI].sum(1); a = G[:, 2*NYRI:].sum(1)
        np.add.at(T, (k, a), 1)
        del G, ts
    return T

MODELS = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "models.json")))
if __name__ == "__main__":
    model, r0, r1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    nchunk = int(os.environ.get("NCHUNK", 16)); chunk = float(os.environ.get("CHUNK", 5e6))
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reps", model); os.makedirs(out, exist_ok=True)
    p = MODELS[model]
    for r in range(r0, r1):
        f = os.path.join(out, "rep%04d.npy" % r)
        if os.path.exists(f): continue
        t0 = time.time()
        seed = int(hashlib.md5(model.encode()).hexdigest()[:7], 16) * 10000 + r
        T = one_rep(model, p, seed, nchunk, chunk)
        np.save(f + ".tmp.npy", T); os.replace(f + ".tmp.npy", f)
        print(model, r, "%.1fs" % (time.time() - t0), "sites", int(T.sum()), flush=True)
