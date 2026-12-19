# Stage B/C streaming worker: 1000G phase 3 v5b (hg19) genotypes for YRI (counts) and GBR/CHB (per individual),
# Vindija33.19 snpAD mq25/mapab100 genotypes, plus 10-kb covariate bins (SNP density, YRI-polymorphic density,
# Vindija-callable sites). UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, os, sys, random, time
from multiprocessing import Pool
sys.path.insert(0, "/workspace/ghost-dna/followup/stageB"); import bclib as L
B = L.BASE; SC = B + "scratch/"; os.makedirs(SC + "reg", exist_ok=True)
BIN = 10000
def worker(args):
    ch, beg, end, cls, cols = args
    fn = SC + "reg/%s_%d_%d.npz" % (ch, beg, end)
    if os.path.exists(fn): return fn, "exists"
    try:
        kref = L.parse_tbi(open(SC + "idx/kg%s.tbi" % ch, "rb").read())
        v0, lin = L.start_voff(kref, ch, beg, end)
        nb = (end - beg + BIN - 1) // BIN
        n_all = np.zeros(nb, np.int32); n_yp = np.zeros(nb, np.int32); n_vc = np.zeros(nb, np.int32)
        pos = []; aa_ = []; der_ = []; rows = []
        if v0 is not None:
            txt = L.fetch_until(L.KG % ch, v0, lin, end, "kg_%s_%d" % (ch, beg))
            iy = cols["YRI"]; ig = cols["GBR"]; ic = cols["CHB"]
            idx = np.concatenate([iy, ig, ic])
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
                dos = (g[4 * idx] - 48).astype(np.int8) + (g[4 * idx + 2] - 48).astype(np.int8)
                if aa.upper() != f[4]: dos = 2 - dos      # alt is ancestral -> count derived (= ref)
                rows.append(dos); pos.append(p); aa_.append(aa.isupper()); der_.append(f[3] if aa.upper() == f[4] else f[4])
        arch = np.full(len(pos), -1, np.int8)
        vref = L.parse_tbi(open(SC + "idx/vin%s.tbi" % ch, "rb").read())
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
            M = np.vstack(rows); ny = len(cols["YRI"]); ngb = len(cols["GBR"])
            dY = M[:, :ny].sum(1).astype(np.int16)
            poly = (dY > 0) & (dY < 2 * ny)
            for p, q in zip(np.array(pos)[poly], [1] * int(poly.sum())): n_yp[(p - 1 - beg) // BIN] += 1
            keep = arch >= 1
            np.savez_compressed(fn, pos=np.array(pos)[keep], arch=arch[keep], hiconf=np.array(aa_)[keep], dYRI=dY[keep],
                                gGBR=M[keep, ny:ny+ngb], gCHB=M[keep, ny+ngb:], n_all=n_all, n_yp=n_yp, n_vc=n_vc,
                                n_vcalled_snp=int((arch >= 0).sum()), cls=cls)
        else:
            np.savez_compressed(fn, pos=np.zeros(0, int), n_all=n_all, n_yp=n_yp, n_vc=n_vc, n_vcalled_snp=0, cls=cls)
        return fn, "ok %d snps, %d vindija-derived" % (len(pos), int((arch >= 1).sum()))
    except L.BudgetStop:
        return fn, "BUDGET"
if __name__ == "__main__":
    import pandas as pd, zlib
    panel = pd.read_csv(SC + "panel.txt", sep="\t")
    hdr = None
    buf = L.http(L.KG % "22", 0, 400000, tag="kg_header")
    txt = b"".join(dd for i, bs, dd in L.bgzf_iter2(buf))
    for l in txt.split(b"\n"):
        if l.startswith(b"#CHROM"): hdr = l.decode().rstrip().split("\t")[9:]; break
    col = {s: j for j, s in enumerate(hdr)}
    cols = {p: np.array([col[s] for s in panel[panel["pop"] == p]["sample"] if s in col]) for p in ["YRI", "GBR", "CHB"]}
    json.dump({p: [hdr[j] for j in v] for p, v in cols.items()}, open(B + "samples_BC.json", "w"))
    J = json.load(open(B + "jobs_BC.json"))
    jobs = [(c, s, e, cls, cols) for c, s, e, cls in J]
    random.Random(7).shuffle(jobs)
    t0 = time.time(); done = 0; stop = False
    with Pool(int(os.environ.get("NPROC", 6))) as pool:
        for fn, msg in pool.imap_unordered(worker, jobs):
            done += 1
            if msg == "BUDGET": stop = True
            if done % 20 == 0 or done == len(jobs) or stop:
                print(done, "/", len(jobs), os.path.basename(fn), msg, "GB %.3f" % (L.used() / 1e9), "%.0f s" % (time.time() - t0), flush=True)
            if stop: print("BUDGET STOP", flush=True); pool.terminate(); break
    print("TOTAL_GB %.3f" % (L.used() / 1e9), "FINISHED", flush=True)
