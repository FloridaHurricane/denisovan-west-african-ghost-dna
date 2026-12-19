# Stage U streaming: 1000G phase 3 v5b YRI (108 individuals, 216 haplotypes) biallelic SNPs for planned hg19 intervals (chr18-22). Byte-clipped tabix range reads with hard budget stop.
import sys, os, json, time, numpy as np
from multiprocessing import Pool
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); from ulib import *
os.makedirs(SC + "reg", exist_ok=True)
names = json.load(open("/workspace/ghost-dna/followup/stageB/samples_BC.json"))["YRI"]
def header_cols():
    f = SC + "yri_cols.json"
    if os.path.exists(f): return json.load(open(f))
    buf = L.http(L.KG % "22", 0, 400000, tag="kg_header"); txt = b"".join(dd for i, bs, dd in L.bgzf_iter2(buf))
    hdr = [l for l in txt.split(b"\n") if l.startswith(b"#CHROM")][0].decode().rstrip().split("\t")[9:]
    col = {s: j for j, s in enumerate(hdr)}; c = [col[s] for s in names]; json.dump(c, open(f, "w")); return c
def worker(args):
    ch, beg, end, iy = args; iy = np.array(iy)
    fn = SC + "reg/%s_%d_%d.npz" % (ch, beg, end)
    if os.path.exists(fn): return fn, "exists"
    try:
        tb = SC + "idx/kg%s.tbi" % ch; refs = L.parse_tbi(open(tb, "rb").read()); lin = None
        v0, lin = L.start_voff(refs, ch, max(beg, 1), end)
        pos = []; rows = []
        if v0 is not None:
            txt = L.fetch_until(L.KG % ch, v0, lin, end, "kg_%s_%d" % (ch, beg))
            for l in txt.split(b"\n"):
                f = l.split(b"\t", 9)
                if len(f) < 10: continue
                try: p = int(f[1])
                except: continue
                if p < beg: continue
                if p > end: break
                if len(f[3]) != 1 or len(f[4]) != 1 or b"VT=SNP" not in f[7]: continue
                g = np.frombuffer(f[9], dtype=np.uint8)
                if len(g) < 4 * 2504 - 1: continue
                h = np.empty(2 * len(iy), np.uint8); h[0::2] = g[4 * iy] - 48; h[1::2] = g[4 * iy + 2] - 48
                s = h.sum()
                if s == 0 or s == len(h): continue
                pos.append(p); rows.append(np.packbits(h))
        np.savez_compressed(fn, pos=np.array(pos, np.int64), H=np.array(rows, np.uint8).reshape(len(rows), -1), nhap=2 * len(iy), beg=beg, end=end)
        return fn, "ok %d snps" % len(pos)
    except L.BudgetStop:
        return fn, "BUDGET"
if __name__ == "__main__":
    plan = json.load(open(SC + "plan.json")); iy = header_cols()
    jobs = [(ch, a, b, iy) for ch, a, b in plan["S"] + plan["R"]]
    t0 = time.time(); done = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for fn, msg in pool.imap_unordered(worker, jobs):
            done += 1
            print(done, "/", len(jobs), os.path.basename(fn), msg, "MB %.1f" % (L.used() / 1e6), "%.0f s" % (time.time() - t0), flush=True)
            if msg == "BUDGET": print("BUDGET STOP", flush=True); pool.terminate(); break
    print("TOTAL_MB %.2f" % (L.used() / 1e6), "FINISHED", flush=True)
