# Runs (model, rep) jobs on up to 7 cores; each replicate is saved on finish (checkpointed; reruns skip done reps).
import sys, os, json, time, numpy as np
from multiprocessing import Pool
import sim
def job(a):
    m, r = a
    out = os.path.join(sim.__file__.rsplit('/',1)[0], "reps", m); os.makedirs(out, exist_ok=True)
    f = os.path.join(out, "rep%04d.npy" % r)
    if os.path.exists(f): return m, r, 0.0
    import hashlib
    t = time.time(); seed = int(hashlib.md5(m.encode()).hexdigest()[:7], 16) * 10000 + r
    T = sim.one_rep(m, sim.MODELS[m], seed, 16, 5e6)
    np.save(f + ".tmp.npy", T); os.replace(f + ".tmp.npy", f)
    return m, r, time.time() - t
if __name__ == "__main__":
    pattern, r0, r1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    import re
    models = [m for m in sim.MODELS if re.fullmatch(pattern, m)]
    jobs = [(m, r) for r in range(r0, r1) for m in models]
    print("models", len(models), "jobs", len(jobs), flush=True)
    t0 = time.time(); n = 0
    with Pool(7) as p:
        for m, r, el in p.imap_unordered(job, jobs):
            n += 1
            if n % 25 == 0 or n == len(jobs): print("%d/%d done, %.0fs elapsed, last %s rep%d %.1fs" % (n, len(jobs), time.time()-t0, m, r, el), flush=True)
    print("FINISHED", flush=True)
