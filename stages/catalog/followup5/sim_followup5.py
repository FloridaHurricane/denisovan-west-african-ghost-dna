#!/usr/bin/env python3
"""Follow-up 5 (part 6): part 5's real-map design with the deCODE 2019 sex-averaged map (UCSC hg38 track,
Halldorsson et al. 2019) and the pyrho YRI map (Spence & Song 2019; Zenodo 11437540), GRCh38.
Same sampled 5-Mb segments as part 5 (same design.json picks). Each simulated window is evaluated twice:
 (U) unmasked, exactly as in parts 2-5;
 (M) masked with the real archaic jointly callable mask (Denisova AND Vindija FilterBed masks, MPI-EVA,
     lifted hg19->hg38) of that real window position: sites outside the mask are dropped, windows with
     < 12,000 callable bases are skipped, and distances/advantages are per 10 kb of callable bases, as in
     the catalog classifier.
Also records the catalog-scale (per 10 kb of the 34-kb window) type for unmasked windows.
Optional gene conversion: --gc rate tract_len.
UNTESTED HYPOTHESIS WORK.
Usage: sim_followup5.py MAPNAME model1,model2 [gc_rate gc_tract]"""
import os, sys, json, time, importlib.util
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, msprime, pyBigWig
from multiprocessing import Pool

F5 = "/workspace/ghost-dna/catalog/followup5/"; F4 = "/workspace/ghost-dna/catalog/followup4/"
spec = importlib.util.spec_from_file_location("base", F5 + "sim_followup4_base.py"); base = importlib.util.module_from_spec(spec); spec.loader.exec_module(base)
c2 = base.c2
L = 5_000_000; WIN = 34000; HALF = 17000
NA, NO = c2.NA, c2.NO
T0 = time.time()
MAPNAME = sys.argv[1]
GC = (float(sys.argv[4]), float(sys.argv[5])) if len(sys.argv) > 5 else None

_MAPS = {}
BW = None
def load_map(ch):
    """interval starts, ends, rate per bp"""
    global BW
    if ch in _MAPS: return _MAPS[ch]
    if MAPNAME == "decode2019":
        if BW is None: BW = pyBigWig.open(F5 + "maps/decode2019_recombAvg_hg38.bw")
        iv = BW.intervals("chr" + ch)
        s = np.array([x[0] for x in iv], dtype=np.int64); e = np.array([x[1] for x in iv], dtype=np.int64); r = np.array([x[2] for x in iv]) * 1e-8
    elif MAPNAME == "pyrho_yri":
        a = np.loadtxt(F5 + "maps/hg38/YRI/YRI_recombination_map_hg38_chr_%s.bed" % ch, skiprows=1, usecols=(1, 2, 3))
        s = a[:, 0].astype(np.int64); e = a[:, 1].astype(np.int64); r = a[:, 2]
    elif MAPNAME == "decode2010":
        a = np.loadtxt(F4 + "maps/genetic_map_Hg38_chr%s.txt" % ch, skiprows=1, usecols=(1, 2))
        p = a[:, 0].astype(np.int64); s = p[:-1]; e = p[1:]; r = a[:-1, 1] * 1e-8
    else:
        raise ValueError(MAPNAME)
    _MAPS[ch] = (s, e, r)
    return _MAPS[ch]

def ratemap_for(seg):
    s, e, r = load_map(seg["chr"]); s0 = seg["start"]; e0 = s0 + L
    m = (e > s0) & (s < e0)
    ss = s[m]; ee = e[m]; rr = r[m]
    pos = [0.0]; rates = []
    for a, b, x in zip(ss, ee, rr):
        a2 = max(a, s0) - s0; b2 = min(b, e0) - s0
        if b2 <= a2: continue
        if a2 > pos[-1]:
            rates.append(0.0); pos.append(float(a2))
        rates.append(float(x)); pos.append(float(b2))
    if pos[-1] < L:
        rates.append(0.0); pos.append(float(L))
    # merge nothing; msprime requires strictly increasing positions
    P = []; R = []
    for p_, r_ in zip(pos[:-1], rates):
        if P and p_ <= P[-1]:
            continue
        P.append(p_); R.append(r_)
    P.append(pos[-1])
    P = np.array(P); R = np.array(R)
    return msprime.RateMap(position=P, rate=R)

def window_rates(seg):
    s, e, r = load_map(seg["chr"]); s0 = seg["start"]
    out = []
    for w in range(L // HALF - 1):
        a = s0 + w * HALF; b = a + WIN
        i = max(0, np.searchsorted(e, a, side="right") - 1); tot = 0.0; cov = 0
        while i < len(s) and s[i] < b:
            lo = max(a, s[i]); hi = min(b, e[i])
            if hi > lo: tot += r[i] * (hi - lo); cov += hi - lo
            i += 1
        out.append(tot / cov * 1e8 if cov >= 0.5 * WIN else np.nan)
    return out

ARCH = {c: np.load(F5 + "maps/arch_npy/%s.npy" % c) for c in map(str, range(1, 23))}
def callable_vec(seg):
    iv = ARCH[seg["chr"]]; s0 = seg["start"]
    v = np.zeros(L, dtype=bool)
    m = (iv[:, 1] > s0) & (iv[:, 0] < s0 + L)
    for a, b in iv[m]:
        v[max(0, a - s0):min(L, b - s0)] = True
    return v

def classify(den_adv, nea_adv, den_vs_nea):
    if den_adv >= 6.0 and nea_adv < 4.0 and den_vs_nea >= 4.0: return "Den"
    if nea_adv >= 6.0 and den_adv < 4.0 and den_vs_nea <= -4.0: return "Nea"
    if den_adv >= 6.0 and nea_adv >= 6.0: return "Both" if abs(den_vs_nea) < 5 else ("DenLean" if den_vs_nea > 0 else "NeaLean")
    if den_adv >= 6.0 or nea_adv >= 6.0: return "DenLean" if den_vs_nea > 0 else "NeaLean"
    return "Neither"

def evaluate2(ts, seed, call):
    tm = msprime.sim_mutations(ts, rate=1.25e-8, random_seed=seed + 7)
    G = tm.genotype_matrix().astype(np.int8)
    pos = tm.tables.sites.position
    NH = NA + NO
    afr = slice(0, NA); ooa = slice(NA, NH)
    den = G[:, NH]; nea = G[:, NH + 1:NH + 4]
    site_ok = call[np.clip(pos.astype(np.int64), 0, L - 1)]
    res = []
    nwin = L // HALF - 1
    for w in range(nwin):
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
            if nb < int(0.05 * NA) or nb > int(0.30 * NA) or ordd.sum() < 100: continue
            f_ooa = float((so >= thr).mean())
            pb = A[:, blk].mean(1); po = A[:, ordd].mean(1)
            dbo = float((pb * (1 - po) + (1 - pb) * po).sum())
            Ab = A[:, blk]; Ao = A[:, ordd]
            d_blk_den = float((Ab != dd[:, None]).mean(0).sum()); d_ord_den = float((Ao != dd[:, None]).mean(0).sum())
            d_blk_nea = float(np.mean([(Ab != nn[:, k][:, None]).mean(0).sum() for k in range(3)]))
            d_ord_nea = float(np.mean([(Ao != nn[:, k][:, None]).mean(0).sum() for k in range(3)]))
            den_adv = d_ord_den - d_blk_den; nea_adv = d_ord_nea - d_blk_nea; den_vs_nea = d_blk_nea - d_blk_den
            typ = classify(den_adv, nea_adv, den_vs_nea)
            dbo10 = dbo * 10000.0 / denom
            rec = {"type": typ, "deep": bool(dbo10 >= 20.0), "f_ooa": f_ooa, "f_afr": nb / NA, "dbo10": dbo10}
            if mode == "U":
                sc = 10000.0 / WIN
                rec["type10k"] = classify(den_adv * sc, nea_adv * sc, den_vs_nea * sc)
            else:
                rec["ncall"] = ncall
            out[mode] = rec
        if "U" in out or "M" in out:
            res.append(out)
    return res

def job(args):
    model, seed, seg = args
    d = base.MODELS[model]()
    rm = ratemap_for(seg)
    kw = {}
    if GC is not None:
        kw = dict(gene_conversion_rate=GC[0], gene_conversion_tract_length=GC[1])
    ts = msprime.sim_ancestry(samples=base.samples_for(model, "MSL"), demography=d, recombination_rate=rm,
                              random_seed=seed, ploidy=2, **kw)
    res = evaluate2(ts, seed, callable_vec(seg))
    wr = window_rates(seg)
    for x in res: x["rate"] = wr[x["w"]]
    return res

if __name__ == "__main__":
    models = sys.argv[2].split(",")
    n = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3].isdigit() else 600
    tag = MAPNAME + ("" if GC is None else "_gc")
    outfn = F5 + "results/sim_followup5_%s.json" % tag
    picks = json.load(open(F4 + "results/design.json"))["picks"][:n]
    out = json.load(open(outfn)) if os.path.exists(outfn) else {}
    for mi, model in enumerate(models):
        jobs = [(model, 7000 + 41 * i + 100019 * mi, picks[i]) for i in range(len(picks))]
        reps = []
        with Pool(4) as p:
            for ri, rr in enumerate(p.imap(job, jobs, chunksize=1)):
                reps.append({"rep": ri, "chr": picks[ri]["chr"], "start": picks[ri]["start"], "stratum": picks[ri]["stratum"],
                             "windows": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()} for x in rr]})
        out[model] = {"n_reps": len(reps), "map": MAPNAME, "gc": GC, "reps": reps}
        print(tag, model, "done", "%.0fs" % (time.time() - T0), "windows", sum(len(x["windows"]) for x in reps), flush=True)
        json.dump(out, open(outfn, "w"))
