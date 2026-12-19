
import sys, json, time, itertools, multiprocessing as mp, os
sys.path.insert(0,'.')
import simlib
os.makedirs('results', exist_ok=True)
base = dict(gen=29, Ne=15000, split=650000, nd=430000, rec=0.52, mu=1.25e-8, n_afr=100, n_ooa=1000)
jobs = []
# ILS grid
for split, Ne, gen in itertools.product([600000, 750000], [10000, 25000], [25, 29]):
    jobs.append((f"ILS_split{split//1000}_Ne{Ne}_gen{gen}", dict(base, split=split, Ne=Ne, gen=gen), 200))
jobs.append(("ILS_base", base, 200))
jobs.append(("ILS_base_rec0.25", dict(base, rec=0.25), 200))
jobs.append(("ILS_base_rec1.0", dict(base, rec=1.0), 200))
jobs.append(("ILS_base_mu1.0e-8", dict(base, mu=1.0e-8), 200))
jobs.append(("ILS_base_mu1.5e-8", dict(base, mu=1.5e-8), 200))
jobs.append(("ILS_base_altai120ka", dict(base, altai=120000), 200))
# mixing
for f, tp in itertools.product([0.01, 0.02], [250000, 150000, 100000, 50000]):
    jobs.append((f"MIX_f{f}_t{tp//1000}ka", dict(base, pulse=(f, tp)), 120))
jobs.append(("MIX_f0.02_t150ka_ghost300", dict(base, pulse=(0.02, 150000), ghost_split=300000), 120))
jobs.append(("MIX_f0.02_t150ka_ghost400", dict(base, pulse=(0.02, 150000), ghost_split=400000), 120))
jobs.append(("MIX_f0.01_t150ka_ghost300", dict(base, pulse=(0.01, 150000), ghost_split=300000), 120))
jobs.append(("MIX_f0.02_t150ka_rec0.25", dict(base, pulse=(0.02, 150000), rec=0.25), 120))
jobs.append(("MIX_f0.02_t150ka_rec1.0", dict(base, pulse=(0.02, 150000), rec=1.0), 120))
if __name__ == "__main__":
    with mp.Pool(2) as pool:
        for name, P, reps in jobs:
            fn = f"results/{name}.json"
            if os.path.exists(fn): continue
            t = time.time()
            r = simlib.run(P, reps, 5_000_000, 1000, pool)
            r["name"] = name; r["seconds"] = time.time() - t
            json.dump(r, open(fn, "w"), indent=1)
            print(name, round(time.time()-t), r["expected_tracts_2p8Gb"]["thr10_div0"], flush=True)
    print("ALL DONE", flush=True)
