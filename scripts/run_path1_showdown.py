#!/usr/bin/env python3
"""GD-80: Head-to-head Path 1 (Super-Archaic Ghost) vs Path 2 (African Stem)
short-patch DNA-copying (gene conversion) showdown.

Uses the EXACT same scoring pipeline, pyrho_yri recombination map (Spence & Song 2019),
design.json 5-Mb segments, archaic jointly callable mask + 1000G strict mask, sample sizes,
mutation rate (1.25e-8), and GC tract length (100 bp) as followup6/rescore_gc.py and
followup6/summarize_gc.py.

Also measures unbroken tract lengths (kb), pyrho_yri genetic lengths (cM), and length-based
mixing ages (100 / cM * 29 yr) for simulated ultra-deep (dbo10 >= 34.15) Africa-only
Denisovan-looking stretches using the exact per-SNP consensus-marker definition from
traits_and_two_waves/partB_two_waves.py.

Published demographic parameter sources:
- Stage Z11 backbone: check2_ratio_sim.py (AFR N=15k, OOA split 60 ka, NEA/DEN split 430 ka,
  human-archaic split 650 ka, GEN=29 yr).
- Super-archaic ghost split: 2.75 Ma (matching 34-stretch median ape-calibrated age 2.76 Ma;
  within Hubisz et al. 2020 PLoS Genetics super-archaic divergence range).
- Ghost -> AFR pulse: 5% at 127 ka (within Durvasula & Sankararaman 2020 Science Advances
  2-19% range; timing matches 34-stretch median length-based mixing age ~127 ka).
- Ghost -> DEN pulse: 5% at 350 ka (matching Prufer et al. 2014 Nature / Hubisz et al. 2020
  PLoS Genetics ~3-6% super-archaic contribution into Altai Denisovan ~300-400 ka).
- Gene conversion rates: 0, 1.5e-8 (quarter), 3.0e-8 (half), 5.9e-8 (full), tract 100 bp
  (Williams et al. 2015 / Halldorsson et al. 2016; matching followup6).

UNTESTED HYPOTHESIS WORK.
Usage: NW=3 ../followup/.venv/bin/python run_path1_showdown.py [NREP]"""

import os, sys, json, time, importlib.util
os.environ["OMP_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True
import numpy as np, msprime
from multiprocessing import Pool

F4 = "/workspace/ghost-dna/catalog/followup4/"
F5 = "/workspace/ghost-dna/catalog/followup5/"
F6 = "/workspace/ghost-dna/catalog/followup6/"
OUT = "/workspace/ghost-dna/catalog/path1_gc_showdown/"
RES = OUT + "results/"
os.makedirs(RES, exist_ok=True)

NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 120
NW = int(os.environ.get("NW", "3"))
GEN = 29.0

# Load followup5 pipeline read-only
sys.argv = ["x", "pyrho_yri", "ragsdale_merger_with_stem_migration", str(NREP)]
spec5 = importlib.util.spec_from_file_location("s5", F5 + "sim_followup5.py")
s5 = importlib.util.module_from_spec(spec5)
spec5.loader.exec_module(s5)
base = s5.base
L, WIN, HALF, NA, NO = s5.L, s5.WIN, s5.HALF, s5.NA, s5.NO
classify = s5.classify

# Path 1 demographic parameters
PATH1_PARAMS = {
    "model_name": "path1_superarchaic_ghost_2.75Ma_afr5pct127ka_den5pct350ka",
    "split_ma": 2.75,
    "f_afr": 0.05,
    "afr_pulse_ka": 127.0,
    "f_den": 0.05,
    "den_pulse_ka": 350.0,
    "ghost_ne": 5000,
    "gen_time_yr": GEN,
    "mutation_rate": 1.25e-8,
    "recomb_map": "pyrho_yri",
}

def make_demography():
    return base.ghost_both(
        PATH1_PARAMS["split_ma"],
        PATH1_PARAMS["f_den"],
        PATH1_PARAMS["den_pulse_ka"],
        PATH1_PARAMS["f_afr"],
        PATH1_PARAMS["afr_pulse_ka"],
        gne=PATH1_PARAMS["ghost_ne"],
    )

SAMPLES = base.samples_for("ghostboth_split2Ma_den5pct_350ka_afr2pct_150ka", "MSL")

# pyrho_yri cM helper for tract length-age calculation
_PYRHO = {}
def cm_pyrho(ch, s, e):
    if ch not in _PYRHO:
        arr = []
        fn = F5 + "maps/hg38/YRI/YRI_recombination_map_hg38_chr_%s.bed" % ch
        with open(fn) as fh:
            for line in fh:
                if line.startswith("#"): continue
                t = line.split()
                arr.append((int(t[1]), int(t[2]), float(t[3])))
        _PYRHO[ch] = np.array(arr, dtype=np.float64)
    a = _PYRHO[ch]
    m = (a[:, 1] > s) & (a[:, 0] < e)
    ov = np.minimum(a[m, 1], e) - np.maximum(a[m, 0], s)
    return float((a[m, 2] * ov).sum()) * 100.0

def measure_unbroken_tract(pos, G_afr, blk, ordd, s, e, seg_chr, seg_start):
    """Exact per-SNP consensus-marker unbroken tract length from partB_two_waves.py.
    Marker = majority allele of deep African group (blk) differs from majority allele
    of ordinary African group (ordd), within +-150 kb of core [s, e].
    Tract = longest cluster of markers (gaps <= 5 kb) overlapping [s, e]."""
    B = max(0, s - 150000)
    E = min(L, e + 150000)
    in_reg = (pos >= B) & (pos < E)
    rpos = pos[in_reg]
    if len(rpos) < 10:
        return None
    Gr = G_afr[in_reg]
    fb = Gr[:, blk].mean(1)
    fo = Gr[:, ordd].mean(1)
    mk_mask = (fb >= 0.5) != (fo >= 0.5)
    mkpos = rpos[mk_mask]
    if len(mkpos) < 2:
        return None
    # Cluster markers with gap <= 5000 bp
    clusters_list = []
    cur = [0]
    for i in range(1, len(mkpos)):
        if mkpos[i] - mkpos[i - 1] > 5000:
            clusters_list.append(cur)
            cur = [i]
        else:
            cur.append(i)
    clusters_list.append(cur)
    core_cl = [cc for cc in clusters_list if any(s <= mkpos[i] < e for i in cc)]
    if not core_cl:
        return None
    main = max(core_cl, key=len)
    first = float(mkpos[main[0]])
    last = float(mkpos[main[-1]])
    length_bp = last - first + 1.0
    g_start = int(seg_start + first)
    g_end = int(seg_start + last)
    cm = cm_pyrho(seg_chr, g_start, g_end + 1)
    age_yr = (100.0 / cm * GEN) if cm > 0 else None
    return {
        "length_kb": round(length_bp / 1000.0, 3),
        "n_markers": len(main),
        "pyrho_cM": round(cm, 5),
        "length_age_yr": round(age_yr, 1) if age_yr is not None else None,
        "censored_L": bool(first - B < 5000),
        "censored_R": bool(E - last < 5000),
    }

def evaluate(ts, seed, call, seg):
    tm = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=seed + 7)
    G = tm.genotype_matrix().astype(np.int8)
    pos = tm.tables.sites.position
    NH = NA + NO; afr = slice(0, NA); ooa = slice(NA, NH)
    den = G[:, NH]; nea = G[:, NH + 1:NH + 4]
    site_ok = call[np.clip(pos.astype(np.int64), 0, L - 1)]
    res = []
    for w in range(L // HALF - 1):
        s, e = w * HALF, w * HALF + WIN
        inw = (pos >= s) & (pos < e)
        out = {"w": w}
        for mode in ("M",):
            m = inw & site_ok
            ncall = int(call[s:e].sum())
            if ncall < 12000: continue
            denom = ncall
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
            tcat = classify(*new)
            rec = {
                "f_ooa": round(f_ooa, 5), "f_afr": round(nb / NA, 4), "nb": nb,
                "simrule": simrule, "dbo10": round(dbo10, 3),
                "deep": bool(dbo10 >= 20.0),
                "type_cat": tcat,
                "adv_cat": [round(x, 3) for x in new],
                "d_blk_den10": round(n_bd * sc, 2), "d_ord_den10": round(n_od * sc, 2),
                "ncall": ncall,
            }
            # Measure unbroken tract length for Africa-only ultra-deep Denisovan-looking hits
            if simrule and f_ooa <= 0.015 and dbo10 >= 34.15 and tcat in ("Den", "DenLean"):
                tr = measure_unbroken_tract(pos, G[:, afr], blk, ordd, s, e, seg["chr"], seg["start"])
                if tr is not None:
                    rec["tract"] = tr
            out[mode] = rec
        if "M" in out:
            res.append(out)
    return res

_GC_CUR = None
def worker_init(gc_val):
    global _GC_CUR
    _GC_CUR = gc_val

def job(args):
    i, seed, seg = args
    d = make_demography()
    kw = dict(gene_conversion_rate=_GC_CUR[0], gene_conversion_tract_length=_GC_CUR[1]) if _GC_CUR is not None else {}
    ts = msprime.sim_ancestry(
        samples=SAMPLES, demography=d, recombination_rate=s5.ratemap_for(seg),
        random_seed=seed, ploidy=2, **kw
    )
    rr = evaluate(ts, seed, s5.callable_vec(seg), seg)
    wr = s5.window_rates(seg)
    for x in rr:
        x["rate"] = None if np.isnan(wr[x["w"]]) else round(float(wr[x["w"]]), 4)
    return rr

if __name__ == "__main__":
    picks = json.load(open(F4 + "results/design.json"))["picks"][:NREP]
    GC_LEVELS = [
        ("nogc", None, "Path 1 Ghost 2.75Ma (5% AFR 127ka, 5% DEN 350ka), no GC"),
        ("gcquarter", (1.5e-8, 100), "Path 1 Ghost 2.75Ma (5% AFR 127ka, 5% DEN 350ka), quarter GC 1.5e-8"),
        ("gchalf", (3.0e-8, 100), "Path 1 Ghost 2.75Ma (5% AFR 127ka, 5% DEN 350ka), half GC 3.0e-8"),
        ("gcfull", (5.9e-8, 100), "Path 1 Ghost 2.75Ma (5% AFR 127ka, 5% DEN 350ka), full GC 5.9e-8"),
    ]
    T_ALL = time.time()
    print(f"=== GD-80 Path 1 GC Showdown | NREP={NREP} | NW={NW} ===", flush=True)
    for tag, gc, label in GC_LEVELS:
        out_fn = RES + f"rescore_pyrho_yri_{tag}_path1_{NREP}.json"
        if os.path.exists(out_fn):
            print(f"[{tag}] already exists at {out_fn}, skipping", flush=True)
            continue
        t0 = time.time()
        jobs = [(i, 9000 + 41 * i, seg) for i, seg in enumerate(picks)]
        reps = []
        with Pool(NW, initializer=worker_init, initargs=(gc,)) as p:
            for (i, seg), rr in zip([(j[0], j[2]) for j in jobs], p.imap(job, jobs, chunksize=1)):
                reps.append({"rep": i, "chr": seg["chr"], "start": seg["start"], "stratum": seg["stratum"], "windows": rr})
                if (i + 1) % 20 == 0 or (i + 1) == NREP:
                    print(f"[{tag}] {i + 1}/{NREP} done in {time.time() - t0:.1f}s", flush=True)
        dt = time.time() - t0
        payload = {
            PATH1_PARAMS["model_name"]: {
                "n_reps": len(reps),
                "map": "pyrho_yri",
                "gc": list(gc) if gc is not None else None,
                "label": label,
                "params": PATH1_PARAMS,
                "elapsed_sec": round(dt, 1),
                "reps": reps,
            }
        }
        with open(out_fn, "w") as fh:
            json.dump(payload, fh)
        print(f"[{tag}] SAVED {out_fn} ({dt:.1f}s)", flush=True)
    print(f"=== ALL 4 GC LEVELS COMPLETE in {time.time() - T_ALL:.1f}s ===", flush=True)
