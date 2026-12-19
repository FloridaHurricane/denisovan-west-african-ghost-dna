# Stage O (UNTESTED-HYPOTHESIS WORK): can a Denisovan-ONLY effect lower the Denisovan polarity statistic A and so create a Neanderthal-minus-Denisovan excess
# (stage N: Altai Neanderthal/Vindija minus Denisova about +0.23 to +0.27 in Africa-private windows, no excess in TRACE-shared windows)? msprime/demes, no downloads.
# Baselines: A1 = Ragsdale et al. 2023 merger-with-stem-migration (demes); COUS = Cousins-like deep structure (ghost group split 1.5 Ma, 20% admixture at 300 ka into all modern humans).
# Effects (all in the Denisovan deme only; the sampled Vindija-like Neanderthal never receives them):
#   none     : baseline (Denisovan split from the Neanderthal lineage 420 ka, Ne 2,500, sampled 70 ka; as stage M)
#   g2d      : pulse from the African ghost group lineage into the Denisovan (A1: stem2; COUS: G0), size f, time t ka (backward-time mass migration for COUS)
#   sup      : (A1 only) a separate deep ghost group ("SUP") that split from stem2 T_sup Ma ago contributes f to the Denisovan at 250 ka (superarchaic-like input)
#   supout   : (A1 only) as sup but SUP splits from the root at 1.653 Ma (an outgroup to both African clades)
#   dem      : demography only (no gene flow): Denisovan split T_ND ka (420, 500) and Denisovan Ne (500, 2,500, 10,000)
# Seeds = md5 of "O|model|config" (reproducible; no hash()).
import sys, os, json, hashlib, numpy as np, msprime, demes
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import sim_I as SI; import pol_I as P
F = SI.F; SM = SI.SM; O = "/workspace/ghost-dna/followup/stageO/"; OUT = O + "scratch/sim/"
G = 29.0; T_ND0, T_DS, N_D0 = 420e3, 70e3, 2500
def cfgs():
    out = []
    for m in ("A1_Ragsdale2023_merger", "COUS"):
        out.append((m, "none", "none", {}))
        for f in (0.01, 0.03, 0.10, 0.20): out.append((m, "g2d_t250_f%d" % round(f * 100), "g2d", dict(t=250, f=f)))
        out.append((m, "g2d_t350_f10", "g2d", dict(t=350, f=0.10)))
        out.append((m, "dem_TND500", "dem", dict(T_ND=500e3, N_D=N_D0)))
        out.append((m, "dem_ND500", "dem", dict(T_ND=T_ND0, N_D=500)))
        out.append((m, "dem_ND10000", "dem", dict(T_ND=T_ND0, N_D=10000)))
    for Ts in (1.0e6, 1.4e6):
        for f in (0.03, 0.10, 0.20): out.append(("A1_Ragsdale2023_merger", "sup_T%.1fMa_f%d" % (Ts / 1e6, round(f * 100)), "sup", dict(T_sup=Ts, f=f)))
    out.append(("A1_Ragsdale2023_merger", "supout_f10", "supout", dict(f=0.10)))
    # extension (run after the first grid): larger / earlier ghost-group inputs into the Denisovan
    for f in (0.05, 0.20, 0.30): out.append(("COUS", "g2d_t350_f%d" % round(f * 100), "g2d", dict(t=350, f=f)))
    out.append(("COUS", "g2d_t400_f10", "g2d", dict(t=400, f=0.10)))
    for f in (0.20, 0.30): out.append(("A1_Ragsdale2023_merger", "g2d_t350_f%d" % round(f * 100), "g2d", dict(t=350, f=f)))
    return out
def setup(m, kind, p):
    T_ND = p.get("T_ND", T_ND0); N_D = p.get("N_D", N_D0)
    if m in F.RAG:
        g = demes.load(F.F + "ragsdale2023_demes/demes_models/" + F.RAG[m]); d = g.asdict()
        d["demes"].append({"name": "CHB", "ancestors": ["CEU"], "start_time": 23000, "epochs": [{"end_time": 0, "start_size": 1000, "end_size": 13100}]})
        d["demes"].append({"name": "DEN", "ancestors": ["Vindija"], "start_time": T_ND, "epochs": [{"end_time": 60000, "start_size": N_D}]})
        if kind == "g2d": d.setdefault("pulses", []).append({"sources": ["stem2"], "dest": "DEN", "time": float(p["t"] * 1000), "proportions": [p["f"]]})
        if kind in ("sup", "supout"):
            anc = "stem2" if kind == "sup" else "anc"; st = p["T_sup"] if kind == "sup" else float(g.demes[0].epochs[0].end_time)
            d["demes"].append({"name": "SUP", "ancestors": [anc], "start_time": float(st), "epochs": [{"end_time": 200000.0, "start_size": 10000}]})
            d.setdefault("pulses", []).append({"sources": ["SUP"], "dest": "DEN", "time": 250000.0, "proportions": [p["f"]]})
        return msprime.Demography.from_demes(demes.Graph.fromdict(d)), "Vindija", 50000 / G + 1e-3, T_DS / G
    S = SI.setup(m); dem = S["d"]
    dem["NEA"].initially_active = True; dem.add_population(name="DEN", initial_size=N_D, initially_active=True)
    dem.add_population_split(time=T_ND / G, derived=["DEN"], ancestral="NEA")
    if kind == "g2d": dem.add_mass_migration(time=p["t"] * 1000 / G, source="DEN", dest="G0", proportion=p["f"])
    dem.sort_events(); return dem, S["vpop"], S["vtime"], T_DS / G
def chunk(m, kind, p, seed, cr_v=0.69, cr_d=0.65):
    dem, vp, vt, dt = setup(m, kind, p)
    samples = [msprime.SampleSet(SI.NYD, population="YRI", ploidy=2), msprime.SampleSet(SI.NNA, population="CEU", ploidy=2), msprime.SampleSet(SI.NNA, population="CHB", ploidy=2),
               msprime.SampleSet(1, population=vp, time=vt, ploidy=2), msprime.SampleSet(1, population="DEN", time=dt, ploidy=2)]
    ts = msprime.sim_ancestry(samples=samples, demography=dem, sequence_length=SI.CH, recombination_rate=SM.RHO, random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=SM.MU, model=msprime.BinaryMutationModel(), discrete_genome=True, random_seed=seed + 1)
    Gm = ts.genotype_matrix(); pos = ts.tables.sites.position.astype(np.int64); ny = 2 * SI.NYD; o = ny + 4 * SI.NNA
    Y = Gm[:, :ny]; na = Gm[:, ny:o].mean(1); vin = Gm[:, o:o + 2].sum(1).astype(np.int8); den = Gm[:, o + 2:o + 4].sum(1).astype(np.int8)
    rng = np.random.default_rng(seed + 7); vin[rng.random(len(vin)) > cr_v] = -1; den[rng.random(len(den)) > cr_d] = -1
    k = Y.sum(1); poly = (k > 0) & (k < ny); pos, Y, na, vin, den = pos[poly], Y[poly], na[poly], vin[poly], den[poly]
    p_ = Y.mean(1); pis = float((2 * p_ * (1 - p_) * ny / (ny - 1)).sum()); rows = []
    for wi, a in enumerate(range(0, int(SI.CH), 50000)):
        w = P.best_window(pos, Y, den, na, a, a + 50000)
        if w is None: continue
        wv = P.window(pos, Y, vin, na, w["s0"], w["s0"] + P.SUB)
        w["vin"] = {k_: wv[k_] for k_ in ("N_out", "N_in", "N_H")} if wv else None; w["den"] = {k_: w[k_] for k_ in ("N_out", "N_in", "N_H")}; w["wi"] = wi; rows.append(w)
    return rows, pis
def job(arg):
    c, r = arg; m, name, kind, p = c; f_ = OUT + "%s__%s_%03d.json" % (m, name, r)
    if os.path.exists(f_): return m, name, r, "exists"
    seed = (int(hashlib.md5(("O|%s|%s" % (m, name)).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    rows, pis = chunk(m, kind, p, seed)
    json.dump(dict(rows=rows, pi_sum=pis, bp=SI.CH, seed=seed), open(f_ + ".tmp", "w")); os.replace(f_ + ".tmp", f_); return m, name, r, "ok %d windows" % len(rows)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); r0, r1 = int(sys.argv[1]), int(sys.argv[2])
    J = [(c, r) for r in range(r0, r1) for c in cfgs()]; n = 0; bad = 0
    with Pool(int(os.environ.get("NPROC", 3))) as pool:
        for res in pool.imap_unordered(job, J):
            n += 1; print(n, len(J), *res, flush=True)
            if res[3].startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
