#!/usr/bin/env python3
"""Check 2: does the Africa-only filter remove Neanderthal-matching deep stretches more often than
Denisovan-matching ones (Neanderthal flow into non-Africans)?  msprime, Stage Z11 demography, real sample
sizes (1,322 African + 2,992 non-African haplotypes), 3 Neanderthal + 1 Denisovan archaic haplotypes.
Each deep African-minority stretch is classified with the catalog's own rules, first with the strict
Africa-only rule (<=1.5% of non-African copies) and then with a relaxed rule (up to 10%).
Also check (b): ages of Africa-only Denisovan-only 34-kb stretches on the 0.68 cM/Mb map and the chr10 D map.
UNTESTED HYPOTHESIS WORK."""
import os, sys, json, time
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, msprime
from multiprocessing import Pool

FU = "/workspace/ghost-dna/catalog/followup/"
GEN = 29; WIN = 34000; HALF = 17000; BLK = 5_000_000
NA, NO = 1322, 2992
T0 = time.time()

def demography(nea_pulse):
    G = lambda y: y / GEN
    d = msprime.Demography()
    d.add_population(name="AFR", initial_size=15000)
    d.add_population(name="OOA", initial_size=20000, growth_rate=np.log(10) / G(25000))
    d.add_population(name="NEA", initial_size=3000)
    d.add_population(name="DEN", initial_size=5000)
    d.add_population(name="ND", initial_size=5000)
    d.add_population(name="ANC", initial_size=15000)
    d.add_population_parameters_change(time=G(25000), initial_size=2000, growth_rate=0, population="OOA")
    if nea_pulse > 0:
        # Neanderthals contribute to non-Africans (backward: OOA lineages move into NEA)
        d.add_mass_migration(time=G(55000), source="OOA", dest="NEA", proportion=nea_pulse)
    d.add_mass_migration(time=G(60000), source="OOA", dest="AFR", proportion=1.0)
    d.add_population_split(time=G(430000), derived=["NEA", "DEN"], ancestral="ND")
    d.add_population_split(time=G(650000), derived=["AFR", "ND"], ancestral="ANC")
    d.sort_events()
    return d

# chr10 D local HapMap map (hg19 chr10:64,010,408-69,010,408), rebuilt from UCSC if available; else uniform
def chr10d_ratemap():
    fn = FU + "scratch/chr10_recomb_ucsc.json"
    if not os.path.exists(fn):
        return None
    rows = json.load(open(fn))
    return rows

def simulate(args):
    seed, nea_pulse, rec = args
    d = demography(nea_pulse)
    samples = [msprime.SampleSet(NA, population="AFR", ploidy=1),
               msprime.SampleSet(NO, population="OOA", ploidy=1),
               msprime.SampleSet(1, population="DEN", time=65000 / GEN, ploidy=1),
               msprime.SampleSet(3, population="NEA", time=0, ploidy=1)]  # ages: Altai 122k, Vindija 52k, Chagyrskaya 80k -> use per-sample below
    ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=BLK, recombination_rate=rec * 1e-8,
                              random_seed=seed, ploidy=2)
    return ts

def simulate_nea_ages(seed, nea_pulse, rec):
    d = demography(nea_pulse)
    samples = [msprime.SampleSet(NA, population="AFR", ploidy=1),
               msprime.SampleSet(NO, population="OOA", ploidy=1),
               msprime.SampleSet(1, population="DEN", time=65000 / GEN, ploidy=1),
               msprime.SampleSet(1, population="NEA", time=122000 / GEN, ploidy=1),
               msprime.SampleSet(1, population="NEA", time=52000 / GEN, ploidy=1),
               msprime.SampleSet(1, population="NEA", time=80000 / GEN, ploidy=1)]
    return msprime.sim_ancestry(samples=samples, demography=d, sequence_length=BLK, recombination_rate=rec * 1e-8,
                                random_seed=seed, ploidy=2)

def tmrca_matrix(ts, nodes_a, nodes_b, nwin):
    """mean TMRCA (years) between two node sets per window (avg over trees weighted by span)."""
    out = np.zeros(nwin); wsum = np.zeros(nwin)
    for tree in ts.trees():
        l, r = tree.interval
        # window index by midpoint overlap: accumulate over windows overlapped
        i0 = max(0, int(l // HALF) - 1); i1 = min(nwin - 1, int(r // HALF))
        vals = []
        for a in nodes_a:
            for b in nodes_b:
                vals.append(tree.tmrca(a, b))
        v = np.mean(vals) * GEN
        for i in range(i0, i1 + 1):
            s = max(l, i * HALF); e = min(r, i * HALF + WIN)
            if e > s:
                out[i] += v * (e - s); wsum[i] += (e - s)
    return out / np.maximum(wsum, 1)

def evaluate(ts, seed):
    tm = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=seed + 7)
    nH = NA + NO
    G = tm.genotype_matrix().astype(np.int8)  # sites x samples
    pos = tm.tables.sites.position
    NH = NA + NO
    afr = slice(0, NA); ooa = slice(NA, NH)
    den = G[:, NH]; nea = G[:, NH + 1:NH + 4]
    res = []
    nwin = BLK // HALF - 1
    for w in range(nwin):
        s, e = w * HALF, w * HALF + WIN
        m = (pos >= s) & (pos < e)
        if m.sum() < 30: continue
        g = G[m]; dd = den[m]; nn = nea[m]
        A = g[:, afr]; O = g[:, ooa]
        fa = A.mean(1); fo = O.mean(1)
        # Africa-private markers (either direction), as in the catalog
        d1 = (fa >= 0.025) & (fo <= 0.01)
        d2 = (fa <= 0.975) & (fo >= 0.99)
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
        if nb < int(0.05 * NA) or nb > int(0.30 * NA) or ordd.sum() < 100: continue
        f_ooa = float((so >= thr).mean())
        pb = A[:, blk].mean(1); po = A[:, ordd].mean(1)
        dbo = float((pb * (1 - po) + (1 - pb) * po).sum())
        def dist(X, arch):  # X: sites x haps subset mean; arch: sites
            return None
        # distances to archaic haplotypes (diffs per window)
        Ab = A[:, blk]; Ao = A[:, ordd]
        d_blk_den = float((Ab != dd[:, None]).mean(0).sum())
        d_ord_den = float((Ao != dd[:, None]).mean(0).sum())
        d_blk_nea = float(np.mean([ (Ab != nn[:, k][:, None]).mean(0).sum() for k in range(3)]))
        d_ord_nea = float(np.mean([ (Ao != nn[:, k][:, None]).mean(0).sum() for k in range(3)]))
        den_adv = d_ord_den - d_blk_den; nea_adv = d_ord_nea - d_blk_nea
        den_vs_nea = d_blk_nea - d_blk_den
        if den_adv >= 6.0 and nea_adv < 4.0 and den_vs_nea >= 4.0: typ = "Den"
        elif nea_adv >= 6.0 and den_adv < 4.0 and den_vs_nea <= -4.0: typ = "Nea"
        elif den_adv >= 6.0 and nea_adv >= 6.0: typ = "Both" if abs(den_vs_nea) < 5 else ("DenLean" if den_vs_nea > 0 else "NeaLean")
        elif den_adv >= 6.0 or nea_adv >= 6.0: typ = "DenLean" if den_vs_nea > 0 else "NeaLean"
        else: typ = "Neither"
        # deep: >= 20 diffs/10kb between blk and ordinary (= catalog d_blk_ord >= 20)
        deep = dbo * 10000.0 / WIN >= 20.0
        # age estimate of blk vs ordinary (pairwise TMRCA ~ dbo/(2*mu) )
        age = dbo / WIN / (2 * 1.25e-8 / GEN) / 1e6
        res.append({"w": w, "type": typ, "deep": bool(deep), "f_ooa": f_ooa, "f_afr": nb / NA, "dbo10": dbo * 10000.0 / WIN, "age": age})
    return res

def job(args):
    seed, nea_pulse, rec = args
    ts = simulate_nea_ages(seed, nea_pulse, rec)
    return evaluate(ts, seed)

if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    out = {}
    for label, pulse, rec in [("ILS_noNeaFlow_r1.0", 0.0, 1.0), ("ILS_NeaFlow2pct_r1.0", 0.02, 1.0),
                              ("ILS_NeaFlow2pct_r0.68", 0.02, 0.68), ("ILS_noNeaFlow_r0.68", 0.0, 0.68)]:
        jobs = [(1000 + 31 * i + int(pulse * 1000) * 7 + int(rec * 100), pulse, rec) for i in range(reps)]
        allr = []
        with Pool(4) as p:
            for rr in p.imap_unordered(job, jobs):
                allr.extend(rr)
        summ = {}
        for rule, thr in [("strict_africa_only_1.5pct", 0.015), ("relaxed_10pct", 0.10), ("no_outside_filter", 1.01)]:
            sel = [x for x in allr if x["deep"] and x["f_ooa"] <= thr]
            c = {t: sum(1 for x in sel if x["type"] == t) for t in ["Den", "DenLean", "Nea", "NeaLean", "Both", "Neither"]}
            summ[rule] = c
        deep_all = [x for x in allr if x["deep"]]
        # how many deep Den vs Nea stretches are NOT africa-only
        leak = {}
        for t in ["Den", "Nea"]:
            xs = [x for x in deep_all if x["type"] == t or x["type"] == t + "Lean"]
            leak[t] = {"n_deep": len(xs), "n_not_africa_only": sum(1 for x in xs if x["f_ooa"] > 0.015)}
        ages = [x["age"] for x in allr if x["deep"] and x["f_ooa"] <= 0.015 and x["type"] in ("Den", "DenLean")]
        ages_all_deep = [x["age"] for x in allr if x["deep"] and x["f_ooa"] <= 0.015]
        ages_den_relaxed = [x["age"] for x in allr if x["deep"] and x["type"] in ("Den", "DenLean")]
        out[label] = {"reps_5Mb": reps, "Mb": reps * 5, "summary": summ, "leak": leak,
                      "den_only_africa_only_deep_ages_Ma": [round(a, 2) for a in ages],
                      "n_den_only_africa_only_ge4Ma": sum(1 for a in ages if a >= 4.0),
                      "windows_eval": len(allr),
                      "all_deep_africa_only_ages_Ma": [round(a, 2) for a in ages_all_deep],
                      "den_deep_any_ooa_ages_Ma": [round(a, 2) for a in ages_den_relaxed],
                      "deep_windows": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()} for x in deep_all]}
        print(label, json.dumps({k: v for k, v in out[label].items() if k != "den_only_africa_only_deep_ages_Ma"}), "%.0fs" % (time.time() - T0), flush=True)
        json.dump(out, open(FU + "results/check2_ratio_sim.json", "w"), indent=1)
