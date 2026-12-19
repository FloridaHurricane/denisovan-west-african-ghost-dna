# Stage Z3 fetch+analyze, one region at a time (UNTESTED-HYPOTHESIS WORK). For each planned hg38 region: exact-byte BCF slice from the open gnomAD HGDP+1KG phased v2 release
# -> parse genotypes (1KG YRI, HGDP Mbuti + San, 12 individuals each of 1KG EUR and EAS) -> Stage U tract-shape statistics on YRI TRACE Ghost tracts and matched controls,
# plus the same called haplotype measured against each panel, plus in-panel locus depth -> tiny npz; the BCF slice is deleted right away.
import sys, os, json, time, zlib, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageZ3"); from z3lib import *
import cyvcf2
FL = ST.FL; NIN = ST.NIN; NFL = ST.NFL
GR = json.load(open(SC + "groups.json")); rs = np.random.default_rng(777)
YRI = GR["YRI"]; MB = GR["Mbuti"]; SAN = GR["San"]; EUR = sorted(rs.choice(GR["EUR"], 12, replace=False).tolist()); EAS = sorted(rs.choice(GR["EAS"], 12, replace=False).tolist())
SAMPLES = YRI + MB + SAN + EUR + EAS
PAN = {"YRI": (0, 212), "Mbuti": (212, 236), "San": (236, 248), "EUR": (248, 272), "EAS": (272, 296)}
assert 2 * len(SAMPLES) == 296
k_of = {n: i for i, n in enumerate(YRI)}
T = pd.read_csv(SC + "tracts_chr1_17_hg38.tsv", sep="\t", dtype={"ch": str})
T = T[T.hap.str.split(".").str[0].isin(k_of)].copy()
T["hi"] = [2 * k_of[h.split(".hap")[0]] + int(h.split(".hap")[1]) - 1 for h in T.hap]
CALLS = {}
for (ch, hi), g in T.groupby(["ch", "hi"]): CALLS[(ch, hi)] = (g.s.values, g.e.values)
def any_call(ch, hi, x, y):
    s, e = CALLS.get((ch, hi), (np.array([]), np.array([]))); return bool(((s < y) & (e > x)).any())
def load_region(ch, beg, end, hdr, rid, idx):
    tmp = SC + "tmp_%d.bcf" % os.getpid()
    try:
        BR.fetch(URL % ch, idx, rid, beg, end, hdr, tmp, "gnomad_%s_%d" % (ch, beg))
        v = cyvcf2.VCF(tmp, samples=SAMPLES, threads=1); assert list(v.samples) == [s for s in v.samples]
        order = {s: i for i, s in enumerate(v.samples)}; perm = np.array([order[s] for s in SAMPLES])
        pos = []; rows = []
        for x in v:
            if x.POS <= beg or x.POS > end: continue
            if len(x.REF) != 1 or len(x.ALT) != 1 or len(x.ALT[0]) != 1: continue
            g = x.genotype.array()
            if g.shape[0] != len(SAMPLES) or (g[:, :2] < 0).any(): continue
            h = g[perm, :2].reshape(-1).astype(np.int8)
            s = int(h.sum())
            if s == 0 or s == len(h): continue
            pos.append(x.POS); rows.append(h)
        v.close()
    finally:
        if os.path.exists(tmp): os.remove(tmp)
    return np.array(pos, np.int64), (np.array(rows, np.int8) if rows else np.zeros((0, 296), np.int8))
def z3_stats(pos, G, a, x, y, rng, cov):
    """Copy of stats_U.tract_stats (YRI haps 0-211, 98 random other YRI haplotypes, deeper-of-two rule) that also returns the chosen haplotype and the cross-panel / in-panel statistics."""
    c0, c1 = cov
    if c0 > x - FL or c1 < y + FL: return None
    i0 = np.searchsorted(pos, x - FL); i1 = np.searchsorted(pos, y + FL)
    sub = G[i0:i1]; p = pos[i0:i1]
    oth = np.array([h for h in range(212) if h != a and h != (a ^ 1)]); oth = np.sort(rng.choice(oth, 98, replace=False))
    O = sub[:, oth].astype(np.int8); L = float(y - x); best = None
    ins = (p >= x) & (p < y); left = (p >= x - FL) & (p < x); right = (p >= y) & (p < y + FL)
    for h in (a, a ^ 1):
        xa = sub[:, h].astype(np.int8)[:, None]; D = np.where(xa == 1, 1 - O, O)
        v = D.mean(1); m = v[ins].sum() / L
        if best is None or m > best[0]: best = (m, v, D, h)
    m, v, D, hb = best
    dmin = D[ins].sum(0).min() / L if ins.any() else np.nan
    prof = []
    eL = np.linspace(x - FL, x, NFL + 1); eI = np.linspace(x, y, NIN + 1); eR = np.linspace(y, y + FL, NFL + 1)
    for e in (eL, eI, eR):
        for j in range(len(e) - 1):
            mk = (p >= e[j]) & (p < e[j + 1]); prof.append(v[mk].sum() / (e[j + 1] - e[j]))
    vec = np.array([L, m, v[left].sum() / FL, v[right].sum() / FL, dmin, ins.sum()] + prof, np.float64)
    # cross-panel: chosen haplotype vs each panel (YRI: 24 of the 98 others)
    xa = sub[:, hb].astype(np.int8)[:, None]; cross = []
    for q, hs in (("YRI", oth[:24]), ("Mbuti", np.arange(*PAN["Mbuti"])), ("San", np.arange(*PAN["San"])), ("EUR", np.arange(*PAN["EUR"])), ("EAS", np.arange(*PAN["EAS"]))):
        Q = sub[:, hs].astype(np.int8); Dq = np.where(xa == 1, 1 - Q, Q); vq = Dq.mean(1); fl_ = Dq[left | right]
        cross += [vq[ins].sum() / L, (vq[left].sum() + vq[right].sum()) / (2 * FL), Dq[ins].sum(0).min() / L, fl_.sum(0).min() / (2 * FL)]
    # in-panel locus depth: 12-haplotype subsamples; deepest haplotype's in-tract / flank divergence, and pooled ratio
    inp = []
    for q in ("YRI", "Mbuti", "San", "EUR", "EAS"):
        lo, hi_ = PAN[q]; reps = 1 if q == "San" else 3; rmax = []; ravg = []
        for _ in range(reps):
            hs = np.arange(lo, hi_) if q == "San" else np.sort(rng.choice(np.arange(lo, hi_), 12, replace=False))
            X = sub[:, hs].astype(np.float32); out_ = []
            for mk, den in ((ins, L), (left | right, 2 * FL)):
                Xm = X[mk]; s_ = Xm.sum(0); M = s_[:, None] + s_[None, :] - 2 * (Xm.T @ Xm); out_.append(M.sum(1) / (len(hs) - 1) / den)
            dI, dF = out_; j = int(np.argmax(dI))
            if dF[j] > 0 and dF.mean() > 0: rmax.append(dI[j] / dF[j]); ravg.append(dI.mean() / dF.mean())
        inp += [float(np.mean(rmax)) if rmax else np.nan, float(np.mean(ravg)) if ravg else np.nan]
    return vec, hb, np.array(cross), np.array(inp)
def worker(job):
    ch, beg, end, kind = job; fn = SC + "out/%s_%d_%d_%s.npz" % (ch, beg, end, kind)
    if os.path.exists(fn): return fn, "exists", 0
    try:
        if L.used() > L.LIMIT: return fn, "BUDGET", 0
        hdr, rid = header(ch); idx = csi(ch); b0 = L.used()
        pos, G = load_region(ch, beg, end, hdr, rid, idx); got = L.used() - b0
        rng = np.random.default_rng(zlib.crc32(("%s_%d" % (ch, beg)).encode())); recs = []; meta = []
        if len(pos) < 100: np.savez_compressed(fn, R=np.zeros((0, 68)), meta=np.array([], dtype=object), nsnp=len(pos)); return fn, "few sites %d" % len(pos), got
        cov = (beg, end)
        t = T[(T.ch == ch) & (T.label == "Ghost") & (T.s - FL >= beg) & (T.e + FL <= end)]
        for r in t.itertuples(index=False):
            o = z3_stats(pos, G, r.hi, r.s, r.e, rng, cov)
            if o is None: continue
            vec, hb, cr, ip = o
            recs.append(np.r_[{"S": 0, "P": 1, "O": 2}[r.cls], vec, 0.0, r.post, np.nan, cr, ip]); meta.append((ch, r.s, r.e, r.hap, r.cls, r.post, r.label, hb))
        nlocal = len(t); Ls = t.len.values if len(t) else T[T.label == "Ghost"].len.values
        nctl = max(20, 2 * nlocal); tries = 0; got_c = 0
        while got_c < nctl and tries < 40 * nctl:
            tries += 1; hi = int(rng.integers(0, 212)); Lc = float(rng.choice(Ls)); lo_, hi_ = beg + FL, end - FL - Lc
            if hi_ <= lo_: continue
            x = float(rng.uniform(lo_, hi_)); y = x + Lc
            if any_call(ch, hi, x, y) or any_call(ch, hi ^ 1, x, y): continue
            o = z3_stats(pos, G, hi, x, y, rng, cov)
            if o is None: continue
            vec, hb, cr, ip = o
            recs.append(np.r_[3, vec, 0.0, np.nan, np.nan, cr, ip]); meta.append((ch, x, y, "ctl", "N", np.nan, "ctl", hb)); got_c += 1
        np.savez_compressed(fn, R=np.array(recs).reshape(len(recs), -1), meta=np.array(meta, dtype=object), nsnp=len(pos), bytes=got)
        return fn, "ok %d snps, %d tracts, %d ctl" % (len(pos), nlocal, got_c), got
    except L.BudgetStop: return fn, "BUDGET", 0
    except Exception as e:
        import traceback; return fn, "ERR %r %s" % (e, traceback.format_exc()[-400:]), 0
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(SC + "out", exist_ok=True)
    plan = json.load(open(SC + "plan.json"))["jobs"]; flt = os.environ.get("CHFILTER")
    jobs = [tuple(j) for j in plan if (not flt or j[0] in flt.split(","))]
    print(len(jobs), "jobs; used MB %.1f" % (L.used() / 1e6), flush=True); n = 0; bad = 0; t0 = time.time()
    with Pool(int(os.environ.get("NPROC", 2))) as pool:
        for fn, st, got in pool.imap(worker, jobs):
            n += 1; print(n, len(jobs), os.path.basename(fn), st[:200].replace("\n", " "), "| used %.1f MB" % (L.used() / 1e6), "| %.0f s" % (time.time() - t0), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED used MB %.1f" % (L.used() / 1e6), flush=True)
