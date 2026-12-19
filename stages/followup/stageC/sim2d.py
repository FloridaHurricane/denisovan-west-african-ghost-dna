# Stage C simulator: joint CSFS of YRI x CEU and YRI x CHB at sites typed in a Vindija-like Neanderthal, with
# per-individual masking of true Neanderthal-introgressed tracts in CEU/CHB (mimicking TRACE NEA masking).
# Demography from ../stageB/sim_masked.py (= checkpoint-3/4 Gravel 2011 OOA + archaic background) plus an optional
# deep-structure lineage (as checkpoint 3). UNTESTED-HYPOTHESIS WORK.
import sys, os, time, json, hashlib, numpy as np, msprime
from scipy.stats import hypergeom
sys.path.insert(0, "/workspace/ghost-dna/followup/stageB"); import sim_masked as SM
NY, NE = 20, 20       # diploids simulated per population
PY, PE = 20, 20       # projected haplotypes
def demog(p):
    d = SM.demography(p)
    if "struct" in p:
        T_s, m = p["struct"]
        d.add_population(name="STR", initial_size=14474)
        d.set_symmetric_migration_rate(["YRI", "STR"], m)
        d.add_population_split(time=SM.gen(T_s), derived=["STR"], ancestral="YRI")
        d.sort_events()
    return d
_hp = {}
def hpmf(n, k, m):
    key = (n, k)
    if key not in _hp: _hp[key] = hypergeom(n, k, m).pmf(np.arange(m + 1))
    return _hp[key]
def tracts(ts, dest, t_lo, t_hi, samp):
    mig = ts.tables.migrations
    sel = np.where((mig.dest == dest) & (mig.time >= t_lo) & (mig.time <= t_hi))[0]
    iv = {s: [] for s in samp}
    for i in sel:
        l, r, node = mig.left[i], mig.right[i], mig.node[i]
        tree = ts.at(l)
        while True:
            a, b = max(l, tree.interval.left), min(r, tree.interval.right)
            if a < b:
                for s in tree.samples(node):
                    if s in iv: iv[s].append((a, b))
            if tree.interval.right >= r or not tree.next(): break
    return iv
def one_chunk(p, d, seed, chunk):
    samples = [msprime.SampleSet(NY, population="YRI", ploidy=2), msprime.SampleSet(NE, population="CEU", ploidy=2),
               msprime.SampleSet(NE, population="CHB", ploidy=2), msprime.SampleSet(1, population="NEA", time=SM.gen(50e3), ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=chunk, recombination_rate=SM.RHO, random_seed=seed, record_migrations=True)
    nea = d["NEA"].id
    tnea = min(SM.gen(50e3), 51e3 / 25 - 1)
    eur = list(range(2 * NY, 2 * NY + 4 * NE))
    iv = tracts(ts, nea, tnea - 1e-6, tnea + 1e-6, set(eur))
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=False, random_seed=seed + 1)
    G = ts.genotype_matrix(); pos = ts.tables.sites.position
    kY = G[:, :2 * NY].sum(1); a = G[:, 2 * NY + 4 * NE:].sum(1)
    out = {}
    for name, off in (("CEU", 2 * NY), ("CHB", 2 * NY + 2 * NE)):
        Gm = G[:, off:off + 2 * NE].astype(np.int16)
        masked = np.zeros((len(pos), NE), bool)      # individual masked if either haplotype is in a Neanderthal tract
        for i in range(2 * NE):
            L = sorted(iv.get(off + i, []))
            if not L: continue
            st = np.array([x[0] for x in L]); en = np.array([x[1] for x in L])
            j = np.searchsorted(st, pos, side="right") - 1
            hit = (j >= 0) & (pos < en[np.clip(j, 0, None)])
            masked[:, i // 2] |= hit
        dip = Gm[:, 0::2] + Gm[:, 1::2]
        for mk, M in (("masked", masked), ("raw", np.zeros_like(masked))):
            keep = ~M; n = 2 * keep.sum(1); k = (dip * keep).sum(1)
            T = np.zeros((2 * NY + 1, PE + 1, 3))
            ok = n >= PE
            pairs, inv = np.unique(np.stack([n[ok], k[ok]], 1), axis=0, return_inverse=True)
            pm = np.array([hpmf(int(nn), int(kk), PE) for nn, kk in pairs])
            kyo, ao = kY[ok], a[ok]
            for u in range(len(pairs)):
                sel = inv.ravel() == u
                np.add.at(T, (kyo[sel], slice(None), ao[sel]), pm[u]) if False else None
                cnt = np.zeros((2 * NY + 1, 3)); np.add.at(cnt, (kyo[sel], ao[sel]), 1)
                T += cnt[:, None, :] * pm[u][None, :, None]
            out["%s_%s" % (name, mk)] = T
            if mk == "masked": out["%s_maskfrac" % name] = float(M.mean())
    return out
def one_rep(p, seed, nchunk, chunk):
    d = demog(p); rng = np.random.default_rng(seed); agg = None
    for c in range(nchunk):
        o = one_chunk(p, d, int(rng.integers(1, 2**31 - 1)), chunk)
        if agg is None: agg = {k: np.array(v, float) for k, v in o.items()}
        else:
            for k in agg: agg[k] = agg[k] + np.array(o[k], float)
    for k in agg:
        if k.endswith("maskfrac"): agg[k] = agg[k] / nchunk
    return agg
Y = SM.Y; A = SM.A
MODELS = {
 "N_base": {"N_anc": 18500, "ghosts": []},
 "S_struct_T300_m1e-4": {"N_anc": 18500, "ghosts": [], "struct": (300e3, 1e-4)},
 "Y_T625_f0.0025": {"N_anc": 18500, "ghosts": [Y(625e3, 0.0025)]},
 "Y_T625_f0.005": {"N_anc": 18500, "ghosts": [Y(625e3, 0.005)]},
 "Y_T625_f0.01": {"N_anc": 18500, "ghosts": [Y(625e3, 0.01)]},
 "A_T830_f0.005": {"N_anc": 18500, "ghosts": [A(830e3, 0.005, 120000.0)]},
 "A_T830_f0.01": {"N_anc": 18500, "ghosts": [A(830e3, 0.01, 120000.0)]},
 "B_Y0.0025_A0.005": {"N_anc": 18500, "ghosts": [Y(625e3, 0.0025), A(830e3, 0.005, 120000.0)]},
}
def job(a):
    m, r = a; out = "/workspace/ghost-dna/followup/stageC/simreps/" + m; os.makedirs(out, exist_ok=True)
    f = out + "/rep%04d.npz" % r
    if os.path.exists(f): return m, r, 0.0
    t = time.time(); seed = int(hashlib.md5(("C" + m).encode()).hexdigest()[:7], 16) * 10000 + r
    o = one_rep(MODELS[m], seed, int(os.environ.get("NCHUNK", 16)), 5e6)
    np.savez(f + ".tmp.npz", **o); os.replace(f + ".tmp.npz", f); return m, r, time.time() - t
if __name__ == "__main__":
    from multiprocessing import Pool
    R = int(sys.argv[1]); jobs = [(m, r) for r in range(R) for m in MODELS]; t0 = time.time(); n = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for m, r, el in pool.imap_unordered(job, jobs):
            n += 1
            if n % 20 == 0 or n == len(jobs): print("%d/%d %.0fs last %s %.1fs" % (n, len(jobs), time.time() - t0, m, el), flush=True)
    print("FINISHED", flush=True)
