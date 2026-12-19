#!/usr/bin/env python3
"""GD-58 Check C: inject statistical phasing switch errors into simulated AFR diploids and re-evaluate.
Same seeds/segments as followup5/rescore_catalogmetric.py (pyrho_yri, ragsdale_merger_with_stem_migration), so the
'switch rate 0' arm reproduces the stored rescore. AFR haplotypes are paired as msprime diploids (2i, 2i+1);
within each diploid the phase is swapped at heterozygous sites with probability p (switch error rate per het site).
OOA haplotypes are left untouched. UNTESTED HYPOTHESIS WORK.
Usage: phase_switch_sim.py nreps p1,p2,..."""
import os, sys, json, time, importlib.util
os.environ["OMP_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True
import numpy as np, msprime
F5 = "/workspace/ghost-dna/catalog/followup5/"; F4 = "/workspace/ghost-dna/catalog/followup4/"
OUT = "/workspace/ghost-dna/catalog/followup6/baseline/results/"
NREP = int(sys.argv[1]); PS = [float(x) for x in sys.argv[2].split(",")]
MAPNAME, MODEL = "pyrho_yri", "ragsdale_merger_with_stem_migration"
sys.argv = ["x", MAPNAME, MODEL, str(NREP)]
spec = importlib.util.spec_from_file_location("rc", F5 + "rescore_catalogmetric.py"); rc = importlib.util.module_from_spec(spec); spec.loader.exec_module(rc)
s5 = rc.s5; base = rc.base
L, WIN, HALF, NA, NO = rc.L, rc.WIN, rc.HALF, rc.NA, rc.NO
classify = rc.classify

def add_switches(G, p, rng):
    if p <= 0: return G, 0.0
    G = G.copy(); nsw = 0; nhet = 0
    for i in range(NA // 2):
        a = G[:, 2 * i]; b = G[:, 2 * i + 1]
        het = np.where(a != b)[0]
        nhet += len(het)
        sw = rng.random(len(het)) < p
        nsw += int(sw.sum())
        state = np.zeros(len(a), dtype=np.int8)
        if sw.any():
            idx = het[sw]; state_changes = np.zeros(len(a) + 1, dtype=np.int32)
            np.add.at(state_changes, idx, 1)
            state = (np.cumsum(state_changes[:-1]) % 2).astype(bool)
            ta = a[state].copy(); G[state, 2 * i] = b[state]; G[state, 2 * i + 1] = ta
    return G, (nsw / max(1, nhet))

def evaluate(tm_G, pos, seed, call):
    G = tm_G
    NH = NA + NO; afr = slice(0, NA); ooa = slice(NA, NH)
    den = G[:, NH]; nea = G[:, NH + 1:NH + 4]
    site_ok = call[np.clip(pos.astype(np.int64), 0, L - 1)]
    res = []
    for w in range(L // HALF - 1):
        s, e = w * HALF, w * HALF + WIN
        inw = (pos >= s) & (pos < e)
        out = {"w": w}
        for mode in ("U", "M"):
            m = inw if mode == "U" else (inw & site_ok)
            if mode == "M":
                ncall = int(call[s:e].sum())
                if ncall < 12000: continue
                denom = ncall
            else:
                denom = WIN
            if m.sum() < 30: continue
            g = G[m]; dd = den[m]; nn = nea[m]
            A = g[:, afr]; O = g[:, ooa]
            fa = A.mean(1); fo = O.mean(1)
            d1 = (fa >= 0.025) & (fo <= 0.01); d2 = (fa <= 0.975) & (fo >= 0.99)
            idx = np.where(d1 | d2)[0]
            if len(idx) < 15: continue
            P = A[idx].astype(np.float32).copy(); P[d2[idx]] = 1 - P[d2[idx]]
            Pc = P - P.mean(1, keepdims=True)
            u = np.ones(len(idx), np.float32)
            for _ in range(12):
                v = Pc.T @ u; nv = np.linalg.norm(v)
                if nv < 1e-8: break
                u = Pc @ v; nu = np.linalg.norm(u)
                if nu < 1e-8: break
                u /= nu
            if u.sum() < 0: u = -u
            core = u > 0.25 * u.max()
            if core.sum() < 10: core = np.ones(len(idx), bool)
            sa = P[core].mean(0)
            Po = O[idx].astype(np.float32).copy(); Po[d2[idx]] = 1 - Po[d2[idx]]
            so = Po[core].mean(0)
            thr = max(0.35, 0.5 * float(np.percentile(sa, 99)))
            blk = sa >= thr; ordd = sa <= 0.15
            nb = int(blk.sum())
            if ordd.sum() < 100: continue
            simrule = (nb >= int(0.05 * NA)) and (nb <= int(0.30 * NA))
            catrule = nb >= 10
            if not (simrule or catrule): continue
            f_ooa = float((so >= thr).mean())
            pb = A[:, blk].mean(1); po = A[:, ordd].mean(1)
            dbo = float((pb * (1 - po) + (1 - pb) * po).sum())
            Ab = A[:, blk]; Ao = A[:, ordd]
            sc = 10000.0 / denom
            n_bd = float((Ab != dd[:, None]).sum(0).mean()); n_od = float((Ao != dd[:, None]).sum(0).mean())
            n_bn = float(np.mean([(Ab != nn[:, k][:, None]).sum(0).mean() for k in range(3)]))
            n_on = float(np.mean([(Ao != nn[:, k][:, None]).sum(0).mean() for k in range(3)]))
            new = ((n_od - n_bd) * sc, (n_on - n_bn) * sc, (n_bn - n_bd) * sc)
            dbo10 = dbo * sc
            rec = {"f_ooa": round(f_ooa, 5), "f_afr": round(nb / NA, 4), "nb": nb, "simrule": simrule, "dbo10": round(dbo10, 3),
                   "type_cat": classify(*new)}
            if mode == "M": rec["ncall"] = ncall
            out[mode] = rec
        if "U" in out or "M" in out: res.append(out)
    return res

picks = json.load(open(F4 + "results/design.json"))["picks"][:NREP]
mi = 0
results = {str(p): [] for p in PS}
T0 = time.time()
for i, seg in enumerate(picks):
    seed = 7000 + 41 * i + 100019 * mi
    d = base.MODELS[MODEL]()
    ts = msprime.sim_ancestry(samples=base.samples_for(MODEL, "MSL"), demography=d, recombination_rate=s5.ratemap_for(seg),
                              random_seed=seed, ploidy=2)
    tm = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=seed + 7)
    G0 = tm.genotype_matrix().astype(np.int8); pos = tm.tables.sites.position
    call = s5.callable_vec(seg)
    wr = s5.window_rates(seg)
    for p in PS:
        rng = np.random.default_rng(90000 + i)
        Gp, obs = add_switches(G0, p, rng)
        rr = evaluate(Gp, pos, seed, call)
        for x in rr: x["rate"] = None if np.isnan(wr[x["w"]]) else round(float(wr[x["w"]]), 4)
        results[str(p)].append({"rep": i, "chr": seg["chr"], "start": seg["start"], "stratum": seg["stratum"], "windows": rr,
                                "obs_switch_per_het": obs, "n_sites": int(len(pos))})
    print("rep", i + 1, "%.0fs" % (time.time() - T0), flush=True)
json.dump({"note": "UNTESTED HYPOTHESIS WORK", "model": MODEL, "map": MAPNAME, "n_reps": NREP, "runs": results}, open(OUT + "phase_switch_pyrho_ragsdale_merger_%d.json" % NREP, "w"))
print("done", flush=True)
