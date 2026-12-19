#!/usr/bin/env python3
"""GD-56 diagnostic: re-score simulated windows with the EXACT catalog Tier-1 metric.
Catalog (tier1_scan.py): d_blk_den = MEAN over block haplotypes of (diffs to archaic) per 10 kb of callable bases;
advantages den_adv = d_ord_den - d_blk_den etc., thresholds 6/4/4/5/6.
Simulation (check2_ratio_sim.evaluate, reused by parts 2-6): d_blk_den = SUM over block haplotypes of the
mismatch FRACTION -> inflated by the number of block haplotypes and not put on the per-10-kb scale.
Also records the catalog's own block-size rule (n_blk >= 10, no 5-30% cap) vs the simulation rule (5-30%).
Stores no genotypes. UNTESTED HYPOTHESIS WORK.
Usage: rescore_catalogmetric.py MAP model nreps"""
import os, sys, json, time, importlib.util
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, msprime
F5 = "/workspace/ghost-dna/catalog/followup5/"; F4 = "/workspace/ghost-dna/catalog/followup4/"
MAPNAME, MODEL, NREP = sys.argv[1], sys.argv[2], int(sys.argv[3])
TAG = MAPNAME + ("_gc" if len(sys.argv) > 5 else "")
sys.argv = ["x"] + sys.argv[1:]
spec = importlib.util.spec_from_file_location("s5", F5 + "sim_followup5.py"); s5 = importlib.util.module_from_spec(spec); spec.loader.exec_module(s5)
base = s5.base; c2 = base.c2
L, WIN, HALF, NA, NO = s5.L, s5.WIN, s5.HALF, s5.NA, s5.NO
classify = s5.classify

def evaluate(ts, seed, call):
    tm = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=seed + 7)
    G = tm.genotype_matrix().astype(np.int8); pos = tm.tables.sites.position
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
            # OLD simulation metric (sum over haplotypes of mismatch fraction)
            o_bd = float((Ab != dd[:, None]).mean(0).sum()); o_od = float((Ao != dd[:, None]).mean(0).sum())
            o_bn = float(np.mean([(Ab != nn[:, k][:, None]).mean(0).sum() for k in range(3)]))
            o_on = float(np.mean([(Ao != nn[:, k][:, None]).mean(0).sum() for k in range(3)]))
            old = (o_od - o_bd, o_on - o_bn, o_bn - o_bd)
            # CATALOG metric: mean over haplotypes of diffs, per 10 kb of callable bases
            sc = 10000.0 / denom
            n_bd = float((Ab != dd[:, None]).sum(0).mean()); n_od = float((Ao != dd[:, None]).sum(0).mean())
            n_bn = float(np.mean([(Ab != nn[:, k][:, None]).sum(0).mean() for k in range(3)]))
            n_on = float(np.mean([(Ao != nn[:, k][:, None]).sum(0).mean() for k in range(3)]))
            new = ((n_od - n_bd) * sc, (n_on - n_bn) * sc, (n_bn - n_bd) * sc)
            dbo10 = dbo * sc
            rec = {"f_ooa": round(f_ooa, 5), "f_afr": round(nb / NA, 4), "nb": nb, "simrule": simrule, "dbo10": round(dbo10, 3),
                   "deep": bool(dbo10 >= 20.0),
                   "type_old": classify(*old), "type_cat": classify(*new),
                   "adv_old": [round(x, 3) for x in old], "adv_cat": [round(x, 3) for x in new],
                   "d_blk_den10": round(n_bd * sc, 2), "d_ord_den10": round(n_od * sc, 2)}
            if mode == "M": rec["ncall"] = ncall
            out[mode] = rec
        if "U" in out or "M" in out: res.append(out)
    return res

def job(args):
    i, seed, seg = args
    d = base.MODELS[MODEL]()
    kw = dict(gene_conversion_rate=s5.GC[0], gene_conversion_tract_length=s5.GC[1]) if s5.GC is not None else {}
    ts = msprime.sim_ancestry(samples=base.samples_for(MODEL, "MSL"), demography=d, recombination_rate=s5.ratemap_for(seg),
                              random_seed=seed, ploidy=2, **kw)
    rr = evaluate(ts, seed, s5.callable_vec(seg))
    wr = s5.window_rates(seg)
    for x in rr: x["rate"] = None if np.isnan(wr[x["w"]]) else round(float(wr[x["w"]]), 4)
    return rr

if __name__ == "__main__":
    picks = json.load(open(F4 + "results/design.json"))["picks"][:NREP]
    mi = ["ragsdale_merger_with_stem_migration", "ragsdale_continuous_migration", "cousins2025_structured_split1.5Ma_merge290ka_80_20"].index(MODEL)
    from multiprocessing import Pool
    reps = []
    T0 = time.time()
    jobs = [(i, 7000 + 41 * i + 100019 * mi, seg) for i, seg in enumerate(picks)]
    with Pool(int(os.environ.get("NW", "4"))) as p:
        for (i, seg), rr in zip([(j[0], j[2]) for j in jobs], p.imap(job, jobs, chunksize=1)):
            reps.append({"rep": i, "chr": seg["chr"], "start": seg["start"], "stratum": seg["stratum"], "windows": rr})
            if i % 50 == 49: print(MAPNAME, MODEL, i + 1, "%.0fs" % (time.time() - T0), flush=True)
    json.dump({MODEL: {"n_reps": len(reps), "map": MAPNAME, "gc": s5.GC, "reps": reps}}, open(F5 + "results/rescore_%s_%s_%d.json" % (TAG, MODEL, NREP), "w"))
    print("done", "%.0fs" % (time.time() - T0), flush=True)
