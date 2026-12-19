# Stage A Step 2 calibration: true ghost / Neanderthal tract lengths under a single pre-OOA ghost pulse vs an extra
# West-African-only pulse. UNTESTED HYPOTHESIS work. Uses the checkpoint-3 demography (Gravel 2011 OOA + archaic
# background) from ../sim/sim.py. Tracts are traced exactly via msprime migration records.
import sys, os, json, time, numpy as np, msprime
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sim"))
import sim
G = 29.0
SC = {
 "single_120ka_f1":   [(120e3, 0.01)],
 "single_80ka_f1":    [(80e3, 0.01)],
 "single_200ka_f1":   [(200e3, 0.01)],
 "single120+WA43_f1": [(120e3, 0.01), (43e3, 0.01)],
 "single120+WA43_f0.5": [(120e3, 0.01), (43e3, 0.005)],
 "single120+WA80_f1": [(120e3, 0.01), (80e3, 0.01)],
}
def demog(pulses):
    p = {"N_G": 25000, "T_g": 625e3, "T_adm": pulses[0][0], "f": pulses[0][1], "N_anc": 18500}
    d = sim.demography("ghost", p)
    for t, f in pulses[1:]:
        d.add_mass_migration(time=t / G, source="YRI", dest="GHOST", proportion=f)
    d.sort_events()
    return d
def tracts(ts, dest_pop, tmin, tmax, sample_sets):
    # returns dict pop -> list of tract lengths (bp) for intervals whose lineage moved into dest_pop between tmin..tmax
    mig = ts.tables.migrations
    sel = np.where((mig.dest == dest_pop) & (mig.time >= tmin - 1e-6) & (mig.time <= tmax + 1e-6))[0]
    ivs = {}
    for i in sel:
        l, r, node = mig.left[i], mig.right[i], mig.node[i]
        tree = ts.at(l)
        while True:
            a, b = max(l, tree.interval.left), min(r, tree.interval.right)
            if a < b:
                for s in tree.samples(node):
                    ivs.setdefault(int(s), []).append((a, b))
            if tree.interval.right >= r or not tree.next(): break
    out = {k: [] for k in sample_sets}
    for s, L in ivs.items():
        L.sort(); merged = []
        for a, b in L:
            if merged and a <= merged[-1][1] + 1e-6: merged[-1][1] = max(merged[-1][1], b)
            else: merged.append([a, b])
        for k, ss in sample_sets.items():
            if s in ss: out[k] += [b - a for a, b in merged]
    return out
def run(name, nchunk, chunk, seed):
    pulses = SC[name]; d = demog(pulses)
    samples = [msprime.SampleSet(25, population="YRI", ploidy=2), msprime.SampleSet(25, population="CEU", ploidy=2),
               msprime.SampleSet(25, population="CHB", ploidy=2)]
    res = {"ghost_all": {}, "ghost_recent": {}, "nea": {}}
    rng = np.random.default_rng(seed)
    for c in range(nchunk):
        ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=chunk, recombination_rate=sim.RHO,
                                  record_migrations=True, random_seed=int(rng.integers(1, 2**31 - 1)))
        pid = {pp.name: pp.id for pp in d.populations}
        nodes = ts.tables.nodes
        ss = {}
        for k in ("YRI", "CEU", "CHB"):
            ss[k] = set(int(n) for n in ts.samples() if nodes.population[n] == pid[k])
        t_old = max(t for t, f in pulses) / G
        for key, (dest, tmin, tmax) in {"ghost_all": ("GHOST", 0, 1e9), "ghost_recent": ("GHOST", 0, t_old - 1),
                                         "nea": ("NEA", 49e3 / G - 50, 51e3 / G + 50)}.items():
            o = tracts(ts, pid[dest], tmin, tmax, ss)
            for k, v in o.items(): res[key].setdefault(k, []).extend(v)
    return res
if __name__ == "__main__":
    nchunk = int(os.environ.get("NCHUNK", 40)); chunk = 5e6
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results"); os.makedirs(out, exist_ok=True)
    allr = {}
    for i, name in enumerate(SC):
        t0 = time.time(); r = run(name, nchunk, chunk, 1000 + i)
        allr[name] = {k: {p: [float(x) for x in v] for p, v in d.items()} for k, d in r.items()}
        print(name, "%.0fs" % (time.time() - t0), {k: {p: len(v) for p, v in d.items()} for k, d in r.items()}, flush=True)
        json.dump(dict(Mb=nchunk * chunk / 1e6, scen=SC, res=allr), open(os.path.join(out, "step2_sim_tracts.json"), "w"))
    print("FINISHED", flush=True)
