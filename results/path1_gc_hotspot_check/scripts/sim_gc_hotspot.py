#!/usr/bin/env python3
"""GD-80 tuned confirmation. Head-to-head Path 1 (Super-Archaic Ghost) vs Path 2 (African Stem)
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
OUT = "/workspace/ghost-dna/catalog/path1_gc_hotspot_check/"
RES = OUT + "results/"
os.makedirs(RES, exist_ok=True)

ARGS = list(sys.argv)
NREP = 120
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
    "model_name": "path1_tuned_ghost_2.75Ma_afr1.5pct250ka_den5pct350ka",
    "split_ma": 2.75,
    "f_afr": 0.015,
    "afr_pulse_ka": 250.0,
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
        CUR["f_afr"],
        CUR["afr_pulse_ka"],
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
            if simrule and f_ooa <= 0.015 and dbo10 >= 34.15:
                tr = measure_unbroken_tract(pos, G[:, afr], blk, ordd, s, e, seg["chr"], seg["start"])
                if tr is not None:
                    rec["tract_any"] = tr
                    if tcat in ("Den", "DenLean"):
                        rec["tract"] = tr
            if "tract_any" in rec:
                rec["blk_idx"] = [int(v) for v in np.where(blk)[0]]
            out[mode] = rec
        if "M" in out:
            res.append(out)
    return res


CUR = {}
_GC_CUR = None
_MODE = "design"
def worker_init(gc_val, cur, mode):
    global _GC_CUR, _MODE
    _GC_CUR = gc_val
    _MODE = mode
    CUR.clear(); CUR.update(cur)

sys.path.insert(0, OUT)
from truelib import ghost_intervals_by_hap, true_tracts_for_window

def add_true(ts, rr):
    hits = [x for x in rr if "M" in x and "tract_any" in x["M"]]
    if not hits: return
    H = ghost_intervals_by_hap(ts, NA)
    for x in hits:
        y = x["M"]; s = x["w"] * HALF; e = s + WIN
        car = y.pop("blk_idx")
        tt = {}
        for gap in (0, 5000):
            lens, covs = true_tracts_for_window(H, car, s, e, gap)
            tt["gap%d" % gap] = {"n_carriers_with_ghost": len(lens), "n_carriers": len(car),
                "median_kb": round(float(np.median(lens)) / 1e3, 3) if lens else None,
                "median_ghost_coverage": round(float(np.median(covs)), 4) if covs else None}
        y["true_tract"] = tt
    for x in rr:
        if "M" in x: x["M"].pop("blk_idx", None)

def job(args):
    i, seed, seg = args
    d = make_demography()
    kw = dict(gene_conversion_rate=_GC_CUR[0], gene_conversion_tract_length=_GC_CUR[1]) if _GC_CUR is not None else {}
    if CUR.get("const_r"):
        ts = msprime.sim_ancestry(samples=SAMPLES, demography=d, recombination_rate=CUR["const_r"],
            sequence_length=L, random_seed=seed, ploidy=2, record_migrations=True, **kw)
    else:
        ts = msprime.sim_ancestry(samples=SAMPLES, demography=d, recombination_rate=s5.ratemap_for(seg),
            random_seed=seed, ploidy=2, record_migrations=True, **kw)
    rr = evaluate(ts, seed, s5.callable_vec(seg), seg)
    wr = s5.window_rates(seg) if _MODE == "locus" else None
    for x in rr:
        if wr is not None:
            x["rate"] = None if np.isnan(wr[x["w"]]) else round(float(wr[x["w"]]), 4)
    add_true(ts, rr)
    return rr

if __name__ == "__main__":
    # usage: sim_gc_hotspot.py NREP TAG F_AFR MODE(design|locus) MAP(const|empirical) GC_RATE GC_TRACT [NSUB]
    # design: replicates i=0..NREP-1 of design.json picks, seed 9000+41*i (identical to path1_recomb_check)
    # locus: 34 locus-centred 5-Mb segments x NSUB seeds; seed 50000 + 1000*locus_n + j
    NREP_T = int(ARGS[1]); TAG = ARGS[2]; FA = float(ARGS[3]); MODE = ARGS[4]; MAP = ARGS[5]
    GCR = float(ARGS[6]); GCT = float(ARGS[7]); NSUB = int(ARGS[8]) if len(ARGS) > 8 else 1
    TKA = 250.0
    gc = (GCR, GCT) if GCR > 0 else None
    const_r = 4.11e-9 if MAP == "const" else None
    cur = {"f_afr": FA, "afr_pulse_ka": TKA, "const_r": const_r}
    if MODE == "design":
        picks = json.load(open(F4 + "results/design.json"))["picks"]
        jobs = [(i, 9000 + 41 * i, picks[i]) for i in range(NREP_T)]
    else:
        segs = json.load(open(OUT + "locus_segments.json"))
        jobs = []
        for j in range(NSUB):
            for sg in segs:
                jobs.append((len(jobs), 50000 + 1000 * sg["locus_n"] + j, sg))
    params = dict(PATH1_PARAMS, f_afr=FA, afr_pulse_ka=TKA, gc=(list(gc) if gc else None),
                  recomb_map=("constant 4.11e-09 per bp" if const_r else ("pyrho_yri locus-centred segments" if MODE == "locus" else "pyrho_yri")),
                  segments=MODE)
    out_fn = RES + "gc_%s.json" % TAG
    t0 = time.time(); reps = []
    print("===", TAG, "NJOBS", len(jobs), "NW", NW, "gc", gc, "map", MAP, "mode", MODE, flush=True)
    with Pool(NW, initializer=worker_init, initargs=(gc, cur, MODE)) as p:
        for j, rr in zip(jobs, p.imap(job, jobs, chunksize=1)):
            seg = j[2]
            rec = {"rep": j[0], "chr": seg["chr"], "start": seg["start"], "stratum": seg["stratum"], "windows": rr, "seed": j[1]}
            if MODE == "locus": rec["locus"] = seg["locus"]
            reps.append(rec)
            if len(reps) % 10 == 0 or len(reps) == len(jobs):
                print("[%s] %d/%d done in %.1fs" % (TAG, len(reps), len(jobs), time.time() - t0), flush=True)
    dt = time.time() - t0
    with open(out_fn, "w") as fh:
        json.dump({TAG: {"n_reps": len(reps), "gc": (list(gc) if gc else None), "params": params, "elapsed_sec": round(dt, 1), "reps": reps}}, fh)
    print("[%s] SAVED %s (%.1fs)" % (TAG, out_fn, dt), flush=True)
