#!/usr/bin/env python3
"""Stage Z11: Empirical-recombination-map simulations, expanded admixture grid, and matched Table 2 benchmarks."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import json
import sys
import time
import multiprocessing as mp
import numpy as np
import msprime

sys.path.insert(0, "/workspace/ghost-dna/stageZ11")
import simlib_z11 as S

MAP_ZIP = "/workspace/ghost-dna/stageZ11/scratch/plink.GRCh37.map.zip"
OUT_DIR = "/workspace/ghost-dna/stageZ11/results"
BLOCK_LEN = 5_000_000
N_MUT_DRAWS = 2

# Globals populated before fork (copy-on-write on Linux)
G_BLOCKS = None
G_CHR10_D = None
G_CHR10_TARGET_IDX = 142  # 64,010,408 + 142*17,000 = 66,424,408 (exact hg19 start of chr10 block D!)


def init_data():
    global G_BLOCKS, G_CHR10_D
    G_BLOCKS, _ = S.load_hapmap_blocks(MAP_ZIP, block_len=BLOCK_LEN)
    # Build exact chr10 block D 5-Mb block aligned so window 142 == chr10:66,424,408-66,458,408
    import zipfile
    with zipfile.ZipFile(MAP_ZIP) as zf:
        target = [n for n in zf.namelist() if "chr10." in n and n.endswith(".map")][0]
        pos, cm = [], []
        with zf.open(target) as f:
            for line in f:
                parts = line.decode("utf-8").split()
                if len(parts) >= 4:
                    cm.append(float(parts[2]))
                    pos.append(int(parts[3]))
    pos = np.array(pos, dtype=np.int64)
    cm = np.maximum.accumulate(np.array(cm, dtype=np.float64))
    keep = np.concatenate(([True], np.diff(pos) > 0))
    pos, cm = pos[keep], cm[keep]
    d_s = 66_424_408 - G_CHR10_TARGET_IDX * S.HALF  # 64,010,408
    d_e = d_s + BLOCK_LEN                           # 69,010,408
    G_CHR10_D = (10, d_s, d_e, pos, cm)


def worker_rep(args):
    P, seed, map_mode, block_idx = args
    g = P["gen"]
    d = S.build_demography(P)
    nA, nO = P["n_afr"], P["n_ooa"]
    samples = [
        msprime.SampleSet(nA, population="AFR", time=0, ploidy=1),
        msprime.SampleSet(nO, population="OOA", time=0, ploidy=1),
        msprime.SampleSet(1, population="DEN", time=P.get("altai", S.ALTAI_AGE) / g, ploidy=1),
    ]
    target_idx = None
    if map_mode == "empirical":
        ch, s, e, p_seg, c_seg = G_BLOCKS[block_idx]
        rm, mean_r = S.make_ratemap(p_seg, c_seg, s, e)
        ts = msprime.sim_ancestry(samples=samples, demography=d, recombination_rate=rm, random_seed=seed, ploidy=2)
    elif map_mode == "chr10D":
        ch, s, e, p_seg, c_seg = G_CHR10_D
        rm, mean_r = S.make_ratemap(p_seg, c_seg, s, e)
        ts = msprime.sim_ancestry(samples=samples, demography=d, recombination_rate=rm, random_seed=seed, ploidy=2)
        target_idx = G_CHR10_TARGET_IDX
    elif map_mode == "uniform":
        mean_r = float(P["rec"])
        ts = msprime.sim_ancestry(
            samples=samples,
            demography=d,
            sequence_length=BLOCK_LEN,
            recombination_rate=mean_r * 1e-8,
            random_seed=seed,
            ploidy=2,
        )
    else:
        raise ValueError(map_mode)

    res = S.eval_ts_mutations(ts, P, seed_base=seed * 100, n_mut_draws=N_MUT_DRAWS, target_half_idx=target_idx)
    res["mean_rec_cm_mb"] = mean_r
    return res


def run_job(name, P, reps, map_mode, seed0, pool):
    fn = os.path.join(OUT_DIR, f"{name}.json")
    if os.path.exists(fn):
        return json.load(open(fn))

    t0 = time.time()
    rng = np.random.default_rng(seed0)
    if map_mode == "empirical":
        # Stratified/balanced cycling through shuffled 512 blocks so every autosome is evenly represented
        n_b = len(G_BLOCKS)
        perm = rng.permutation(n_b)
        b_idxs = [int(perm[i % n_b]) for i in range(reps)]
    else:
        b_idxs = [0] * reps

    args = [(P, seed0 + i + 1, map_mode, b_idxs[i]) for i in range(reps)]
    outs = pool.map(worker_rep, args, chunksize=2)

    PW = np.array([o["p_win"] for o in outs], dtype=np.float64)  # (reps, 8)
    p_mean = PW.mean(axis=0)
    p_se = PW.std(axis=0, ddof=1) / np.sqrt(reps) if reps > 1 else np.zeros_like(p_mean)
    exp_mean = p_mean * S.NWIN_GENOME
    exp_se = p_se * S.NWIN_GENOME

    s_a30 = np.sum([o["strata_A30"] for o in outs], axis=0)
    s_all = np.sum([o["strata_all"] for o in outs], axis=0)

    out = dict(
        name=name,
        map_mode=map_mode,
        P=P,
        reps=reps,
        block_len=BLOCK_LEN,
        n_mut_draws=N_MUT_DRAWS,
        Mb_simulated=reps * BLOCK_LEN / 1e6,
        windows_evaluated=int(reps * (BLOCK_LEN // S.HALF - 1)),
        mean_rec_cm_mb=float(np.mean([o["mean_rec_cm_mb"] for o in outs])),
        mean_afr_diffs_per_10kb=float(np.mean([o["mean_afr_rate"] for o in outs])),
        p_afr_only_30=float(np.mean([o["p_afr_only"] for o in outs])),
        p_window={m: float(v) for m, v in zip(S.METRICS, p_mean)},
        p_window_se={m: float(v) for m, v in zip(S.METRICS, p_se)},
        expected_tracts_2p8Gb={m: float(v) for m, v in zip(S.METRICS, exp_mean)},
        expected_tracts_se={m: float(v) for m, v in zip(S.METRICS, exp_se)},
        strata_A30_hits={sn: float(v) for sn, v in zip(S.STRATA_NAMES, s_a30)},
        strata_all_windows={sn: float(v) for sn, v in zip(S.STRATA_NAMES, s_all)},
        seconds=round(time.time() - t0, 1),
    )
    if map_mode == "chr10D":
        TP = np.array([o["target_p"] for o in outs], dtype=np.float64)
        tp_mean = TP.mean(axis=0)
        tp_se = TP.std(axis=0, ddof=1) / np.sqrt(reps) if reps > 1 else np.zeros_like(tp_mean)
        out["chr10D_exact_window_p"] = {m: float(v) for m, v in zip(S.METRICS, tp_mean)}
        out["chr10D_exact_window_se"] = {m: float(v) for m, v in zip(S.METRICS, tp_se)}

    with open(fn, "w") as f:
        json.dump(out, f, indent=1)
    return out


def build_jobs():
    base = dict(gen=29, Ne=15000, split=650000, nd=430000, mu=1.25e-8, n_afr=100, n_ooa=1000, donor="NONE")
    jobs = []
    # Block 1: Empirical vs Uniform & chr10D local map
    jobs.append(("EMP_ILS_base", dict(base), 200, "empirical"))
    jobs.append(("UNIF_ILS_0.52", dict(base, rec=0.52), 200, "uniform"))
    jobs.append(("UNIF_ILS_1.00", dict(base, rec=1.00), 200, "uniform"))
    jobs.append(("EMP_ILS_chr10D", dict(base), 200, "chr10D"))
    jobs.append(("EMP_ILS_mu1.5e-8", dict(base, mu=1.5e-8), 100, "empirical"))

    # 1% Denisovan pulse at 50, 100, 150, 250 ka (Stage Z2 comparison on empirical map) + chr10D local map
    for tp in [50000, 100000, 150000, 250000]:
        jobs.append((f"EMP_MIX_DEN_f0.01_t{tp//1000}ka", dict(base, donor="DEN", pulse=(0.01, tp)), 120, "empirical"))
    jobs.append(("EMP_MIX_DEN_f0.01_t150ka_chr10D", dict(base, donor="DEN", pulse=(0.01, 150000)), 120, "chr10D"))
    jobs.append(("EMP_MIX_DENSIS_f0.01_t150ka", dict(base, donor="DEN_SISTER", ghost_split=300000, pulse=(0.01, 150000)), 100, "empirical"))

    # Block 2A: Expanded Denisovan-related pulse grid (0.05%, 0.1%, 0.25%, 0.5%, 1% x 100, 250, 400, 600 ka)
    for tp in [100000, 250000, 400000, 600000]:
        for f in [0.0005, 0.001, 0.0025, 0.005, 0.01]:
            name = f"EMP_MIX_DEN_f{f}_t{tp//1000}ka"
            if any(j[0] == name for j in jobs):
                continue
            jobs.append((name, dict(base, donor="DEN", pulse=(f, tp)), 100, "empirical"))

    # Block 2B: Expanded Non-Denisovan deep basal ghost grid (split 1.2 Ma; 0.05%..1% x 100, 250, 400, 600 ka)
    for tp in [100000, 250000, 400000, 600000]:
        for f in [0.0005, 0.001, 0.0025, 0.005, 0.01]:
            reps = 100 if f == 0.01 else 60
            name = f"EMP_MIX_BASAL_f{f}_t{tp//1000}ka"
            jobs.append((name, dict(base, donor="BASAL_GHOST", basal_split=1_200_000, ghost_Ne=5000, pulse=(f, tp)), reps, "empirical"))

    return jobs


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    init_data()
    jobs = build_jobs()
    tot_reps = sum(j[2] for j in jobs)
    print(f"Stage Z11 starting: {len(jobs)} scenarios, {tot_reps} x 5-Mb reps ({tot_reps*5/1000:.2f} Gb), 4 workers, n_mut_draws={N_MUT_DRAWS}", flush=True)
    t_all = time.time()
    with mp.Pool(4) as pool:
        for idx, (name, P, reps, map_mode) in enumerate(jobs, 1):
            r = run_job(name, P, reps, map_mode, seed0=100000 + idx * 10000, pool=pool)
            et = r["expected_tracts_2p8Gb"]
            se = r["expected_tracts_se"]
            print(
                f"[{idx:02d}/{len(jobs)}] {name:34s} ({r['seconds']:5.1f}s) | "
                f"A3.0={et['A_3.0_ooa0']:6.1f}±{se['A_3.0_ooa0']:4.1f}  "
                f"A3.0_05={et['A_3.0_ooa05']:6.1f}  "
                f"A5_d10={et['A_5.0_ooa05_div10']:6.1f}  "
                f"Bchr10={et['B_3.0_ooa0_chr10']:6.1f}",
                flush=True,
            )
    print(f"ALL {len(jobs)} SCENARIOS DONE in {(time.time()-t_all)/60:.1f} min.", flush=True)
