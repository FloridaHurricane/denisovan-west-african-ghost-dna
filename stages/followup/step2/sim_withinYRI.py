# Within-YRI calibration: tract lengths of YRI ghost tracts at loci that also carry ghost in non-Africans vs loci that don't.
import sys, os, json, numpy as np, msprime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sim_tracts as S
def run(name, nchunk, seed):
    d = S.demog(S.SC[name]); rng = np.random.default_rng(seed)
    samples = [msprime.SampleSet(25, population="YRI", ploidy=2), msprime.SampleSet(25, population="CEU", ploidy=2), msprime.SampleSet(25, population="CHB", ploidy=2)]
    shared, yonly = [], []
    for c in range(nchunk):
        ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=5e6, recombination_rate=S.sim.RHO, record_migrations=True, random_seed=int(rng.integers(1, 2**31 - 1)))
        pid = {pp.name: pp.id for pp in d.populations}; nodes = ts.tables.nodes
        mig = ts.tables.migrations; sel = np.where(mig.dest == pid["GHOST"])[0]
        ivs = {}
        for i in sel:
            l, r, node = mig.left[i], mig.right[i], mig.node[i]
            tree = ts.at(l)
            while True:
                a, b = max(l, tree.interval.left), min(r, tree.interval.right)
                if a < b:
                    for s in tree.samples(node): ivs.setdefault(int(s), []).append((a, b))
                if tree.interval.right >= r or not tree.next(): break
        Y, N = [], []
        for s, L in ivs.items():
            L.sort(); m = []
            for a, b in L:
                if m and a <= m[-1][1] + 1e-6: m[-1][1] = max(m[-1][1], b)
                else: m.append([a, b])
            (Y if nodes.population[s] == pid["YRI"] else N).extend(m)
        nb = np.zeros(int(5e6 // 1000) + 2, bool)
        for a, b in N: nb[int(a // 1000):int(b // 1000) + 1] = True
        for a, b in Y:
            (shared if nb[int(a // 1000):int(b // 1000) + 1].any() else yonly).append(b - a)
    return shared, yonly
if __name__ == "__main__":
    out = {}
    for i, name in enumerate(["single_120ka_f1", "single120+WA43_f0.5", "single_200ka_f1"]):
        sh, yo = run(name, 120, 77 + i)
        def ex(v): v = np.asarray(v); v = v[v >= 5e4]; return float((v - 5e4).mean()), int(len(v))
        out[name] = dict(shared=ex(sh), yri_only=ex(yo), ratio=round(ex(yo)[0] / ex(sh)[0], 3))
        print(name, out[name], flush=True)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "step2_withinYRI_calibration.json"), "w"), indent=1)
