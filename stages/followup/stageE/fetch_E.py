# Stage E streaming: S (hg19 TRACE shared_all6 units) per-site YRI counts + Vindija genotypes, same filters as stage B (fetch_BC.py).
# Optionally pool windows (cls "P") for re-matched controls. UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, os, sys, time, gzip
from multiprocessing import Pool
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
B = L.BASE; SC = B + "scratch/"; os.makedirs(SC + "reg", exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
BIN = 1000
def get_idx(ch):
    refs = {}
    for tag, U in (("kg", L.KG), ("vin", L.VIN)):
        t = SC + "idx/%s%s.tbi" % (tag, ch)
        if not os.path.exists(t): open(t, "wb").write(gzip.decompress(L.http(U % ch + ".tbi", tag="index_" + tag + ch)))
        refs[tag] = L.parse_tbi(open(t, "rb").read())
    return refs
def worker(args):
    ch, beg, end, cls, iy = args
    fn = SC + "reg/%s_%d_%d.npz" % (ch, beg, end)
    if os.path.exists(fn): return fn, "exists"
    try:
        refs = get_idx(ch); kref = refs["kg"]
        v0, lin = L.start_voff(kref, ch, beg, end)
        nb = (end - beg + BIN - 1) // BIN
        n_all = np.zeros(nb, np.int32); n_yp = np.zeros(nb, np.int32); n_vc = np.zeros(nb, np.int32)
        pos = []; aa_ = []; der_ = []; rows = []
        if v0 is not None:
            txt = L.fetch_until(L.KG % ch, v0, lin, end, "kg_%s_%d" % (ch, beg))
            for l in txt.split(b"\n"):
                f = l.split(b"\t", 9)
                if len(f) < 10: continue
                try: p = int(f[1])
                except: continue
                if p <= beg: continue
                if p > end: break
                if len(f[3]) != 1 or len(f[4]) != 1 or b"VT=SNP" not in f[7]: continue
                n_all[(p - 1 - beg) // BIN] += 1
                ia = f[7].find(b"AA=")
                if ia < 0: continue
                aa = f[7][ia+3:ia+4]
                if aa.upper() not in (f[3], f[4]): continue
                g = np.frombuffer(f[9], dtype=np.uint8)
                if len(g) < 4 * 2504 - 1: continue
                dos = (g[4 * iy] - 48).astype(np.int8) + (g[4 * iy + 2] - 48).astype(np.int8)
                if aa.upper() != f[4]: dos = 2 - dos
                rows.append(dos); pos.append(p); aa_.append(aa.isupper()); der_.append(f[3] if aa.upper() == f[4] else f[4])
        arch = np.full(len(pos), -1, np.int8)
        vref = refs["vin"]
        if ch in vref:
            v1, vl = L.start_voff(vref, ch, beg, end)
            if v1 is not None:
                vt = L.fetch_until(L.VIN % ch, v1, vl, end, "vin_%s_%d" % (ch, beg))
                pi = {p: j for j, p in enumerate(pos)}
                for l in vt.split(b"\n"):
                    f = l.split(b"\t", 10)
                    if len(f) < 10: continue
                    try: p = int(f[1])
                    except: continue
                    if p <= beg: continue
                    if p > end: break
                    gt = f[9].split(b":", 1)[0].decode()
                    if "." in gt: continue
                    n_vc[(p - 1 - beg) // BIN] += 1
                    j = pi.get(p)
                    if j is None: continue
                    als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
                    try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
                    except: continue
                    d = der_[j].decode(); arch[j] = (gg[0] == d) + (gg[1] == d)
        if rows:
            M = np.vstack(rows); dY = M.sum(1).astype(np.int16); ny = len(iy)
            poly = (dY > 0) & (dY < 2 * ny); P = np.array(pos)
            np.add.at(n_yp, (P[poly] - 1 - beg) // BIN, 1)
            keep = arch >= 1
            np.savez_compressed(fn, pos=P[keep], arch=arch[keep], hiconf=np.array(aa_)[keep], dYRI=dY[keep], n_all=n_all, n_yp=n_yp, n_vc=n_vc, cls=cls, beg=beg)
        else:
            np.savez_compressed(fn, pos=np.zeros(0, int), n_all=n_all, n_yp=n_yp, n_vc=n_vc, cls=cls, beg=beg)
        return fn, "ok %d snps, %d vindija-derived" % (len(pos), int((arch >= 1).sum()))
    except L.BudgetStop:
        return fn, "BUDGET"
def make_jobs(S, gap=100000, maxlen=600000):
    out = []; cur = None
    for c, s, e in sorted(S, key=lambda t: (int(t[0][3:]), t[1])):
        if cur and cur[0] == c and s - cur[2] <= gap and e - cur[1] <= maxlen: cur[2] = e
        else:
            if cur: out.append(cur)
            cur = [c, s, e]
    out.append(cur); return [[c[3:], s - 1, e + 1] for c, s, e in out]
if __name__ == "__main__":
    mode = sys.argv[1]
    sets = json.load(open("/workspace/ghost-dna/followup/stageB/sets_BC_hg19.json"))
    J = make_jobs(sets["S"]) if mode in ("estS", "S") else json.load(open(B + "jobs_pool.json"))
    chroms = sorted(set(j[0] for j in J), key=int)
    for c in chroms: get_idx(c)
    if mode == "estS":
        est = 0
        for ch, s, e in J:
            r = get_idx(ch); est += sum(L.est_bytes(r[t], ch, s, e) for t in ("kg", "vin"))
        print("jobs", len(J), "est GB %.3f" % (est / 1e9), "index bytes so far GB %.3f" % (L.used() / 1e9)); sys.exit()
    names = json.load(open("/workspace/ghost-dna/followup/stageB/samples_BC.json"))["YRI"]
    buf = L.http(L.KG % "22", 0, 400000, tag="kg_header"); txt = b"".join(dd for i, bs, dd in L.bgzf_iter2(buf))
    hdr = [l for l in txt.split(b"\n") if l.startswith(b"#CHROM")][0].decode().rstrip().split("\t")[9:]
    col = {s: j for j, s in enumerate(hdr)}; iy = np.array([col[s] for s in names])
    import random; jobs = [(c, s, e, "S" if mode == "S" else "P", iy) for c, s, e in J]; random.Random(7).shuffle(jobs)
    t0 = time.time(); done = 0; stop = False
    with Pool(int(os.environ.get("NPROC", 6))) as pool:
        for fn, msg in pool.imap_unordered(worker, jobs):
            done += 1
            if msg == "BUDGET": stop = True
            if done % 20 == 0 or done == len(jobs) or stop: print(done, "/", len(jobs), os.path.basename(fn), msg, "GB %.3f" % (L.used() / 1e9), "%.0f s" % (time.time() - t0), flush=True)
            if stop: print("BUDGET STOP", flush=True); pool.terminate(); break
    print("TOTAL_GB %.3f" % (L.used() / 1e9), "FINISHED", flush=True)
