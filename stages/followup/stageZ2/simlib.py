
import os
os.environ["OMP_NUM_THREADS"]="1"; os.environ["OPENBLAS_NUM_THREADS"]="1"
import sys, json, time
import numpy as np, msprime
from scipy.stats import poisson

WIN = 34000
OFFS = [0, 17000]
THRS = [10, 7]           # <=3.0 and <=2.2 diffs/10 kb over a 34-kb tract
DIVS = [0, 58, 95]       # extra: mean diffs-to-Denisovan of non-carrier African haplotypes >= 0, 17/10kb, 28/10kb
AFR_FREQ = 0.10
ALTAI_AGE = 70000
SCREEN = 26.0

def build(P):
    g = P["gen"]; G = lambda y: y / g
    N = P["Ne"]
    d = msprime.Demography()
    d.add_population(name="AFR", initial_size=N)
    t_g = G(25000)
    d.add_population(name="OOA", initial_size=20000, growth_rate=np.log(10)/t_g)
    d.add_population(name="NEA", initial_size=3000)
    d.add_population(name="DEN", initial_size=5000)
    ghost = P.get("ghost_split") is not None
    if ghost:
        d.add_population(name="GH", initial_size=5000)
        d.add_population(name="DEN2", initial_size=5000)
    d.add_population(name="ND", initial_size=5000)
    d.add_population(name="ANC", initial_size=N)
    d.add_population_parameters_change(time=t_g, initial_size=2000, growth_rate=0, population="OOA")
    d.add_mass_migration(time=G(P.get("ooa", 60000)), source="OOA", dest="AFR", proportion=1.0)
    if P.get("pulse"):
        f, tp = P["pulse"]
        d.add_mass_migration(time=G(tp), source="AFR", dest=("GH" if ghost else "DEN"), proportion=f)
    if ghost:
        d.add_population_split(time=G(P["ghost_split"]), derived=["GH","DEN"], ancestral="DEN2")
        d.add_population_split(time=G(P["nd"]), derived=["NEA","DEN2"], ancestral="ND")
    else:
        d.add_population_split(time=G(P["nd"]), derived=["NEA","DEN"], ancestral="ND")
    d.add_population_split(time=G(P["split"]), derived=["AFR","ND"], ancestral="ANC")
    d.sort_events()
    return d

def one_rep(args):
    P, seed, L = args
    g = P["gen"]; d = build(P)
    nA, nO = P["n_afr"], P["n_ooa"]
    samples = [msprime.SampleSet(nA, population="AFR", time=0, ploidy=1),
               msprime.SampleSet(nO, population="OOA", time=0, ploidy=1),
               msprime.SampleSet(1, population="DEN", time=P.get("altai", ALTAI_AGE)/g, ploidy=1)]
    ts = msprime.sim_ancestry(samples=samples, demography=d, sequence_length=L,
                              recombination_rate=P["rec"]*1e-8, random_seed=seed, ploidy=2)
    den = nA + nO; mu = P["mu"]
    kth = int(np.ceil(AFR_FREQ * nA)) - 1
    sets = [[i] for i in range(nA)] + [[den]]
    out = []; nc = 0
    for off in OFFS:
        edges = list(np.arange(off, L - WIN + 1e-9, WIN)); edges.append(edges[-1] + WIN)
        w = np.array(([0.0] if off > 0 else []) + edges + ([L] if edges[-1] < L else []))
        full = np.abs(np.diff(w) - WIN) < 1
        DA = np.atleast_2d(ts.divergence(sample_sets=sets, indexes=[(i, nA) for i in range(nA)], windows=w, mode="branch"))
        lamA = mu * DA * WIN
        srt = np.sort(lamA, axis=1)
        for k in np.where(full)[0]:
            pe = np.zeros(len(THRS) * len(DIVS)); pa = 0.0
            if srt[k, kth] <= SCREEN:
                s0, e0 = float(w[k]), float(w[k+1])
                tsw = ts.keep_intervals([[s0, e0]], simplify=False)
                pc = poisson.cdf(THRS[0], srt[k, kth])
                draws = 12 if pc < 0.02 else 50
                ev = np.zeros_like(pe); av = 0
                for r in range(draws):
                    tm = msprime.sim_mutations(tsw, rate=mu, random_seed=int(seed * 1000003 + nc + 1)); nc += 1
                    Gm = tm.genotype_matrix()
                    mism = np.zeros(nA + nO, dtype=int) if Gm.shape[0] == 0 else (Gm != Gm[:, [den]]).sum(axis=0)[:nA + nO]
                    for ti, th in enumerate(THRS):
                        match = mism <= th
                        a = match[:nA].mean() >= AFR_FREQ
                        if ti == 0: av += int(a)
                        if a and match[nA:].sum() == 0:
                            nonc = mism[:nA][~match[:nA]]
                            md = nonc.mean() if len(nonc) else 0.0
                            for di, dv in enumerate(DIVS):
                                if md >= dv: ev[ti * len(DIVS) + di] += 1
                pe = ev / draws; pa = av / draws
            out.append((float(w[k]), pe.tolist(), pa, float(lamA[k].mean()), float(lamA[k].min())))
    return out

def run(P, reps, L, seed0, pool=None):
    args = [(P, seed0 + i, L) for i in range(reps)]
    outs = pool.map(one_rep, args, chunksize=1) if pool else [one_rep(a) for a in args]
    PE = np.array([[x[1] for x in r] for r in outs])        # reps x windows x 6
    PA = np.array([[x[2] for x in r] for r in outs])
    LM = np.array([[x[3] for x in r] for r in outs]); LN = np.array([[x[4] for x in r] for r in outs])
    nwin_genome = 2.8e9 / WIN
    rep_p = PE.mean(axis=1)                                  # reps x 6
    p = rep_p.mean(axis=0); se = rep_p.std(axis=0, ddof=1) / np.sqrt(len(rep_p)) if len(rep_p) > 1 else np.full(6, np.nan)
    names = [f"thr{th}_div{dv}" for th in THRS for dv in DIVS]
    return dict(P=P, reps=reps, L=L, Mb_simulated=reps * L / 1e6, windows=int(PE.shape[0] * PE.shape[1]),
                p_window={n: float(x) for n, x in zip(names, p)},
                p_window_se={n: float(x) for n, x in zip(names, se)},
                expected_tracts_2p8Gb={n: float(x * nwin_genome) for n, x in zip(names, p)},
                expected_tracts_se={n: float(x * nwin_genome) for n, x in zip(names, se)},
                p_afr_only=float(PA.mean()),
                mean_afr_diffs_per_10kb=float(LM.mean()) / (WIN/1e4), min_afr_diffs_per_10kb=float(LN.min()) / (WIN/1e4))
