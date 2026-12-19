# Stage J streaming (UNTESTED-HYPOTHESIS WORK): 1000 Genomes phase 3 v5b (hg19) for chr15,16,20,21 in 5-Mb jobs. Per biallelic SNP with an
# EPO ancestral allele (INFO AA, either case; case kept): derived-allele haplotypes for 10 YRI + 10 GWD targets, and whether the derived allele is seen in
# the outgroups (EUR+EAS, 1,006 individuals; LWK, 99 individuals).
import sys, os, gzip, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
J = "/workspace/ghost-dna/followup/stageJ/"; SC = J + "scratch/"; L.LOG = J + "bytes_J.log"; L.LIMIT = float(os.environ.get("J_LIMIT", 2.3e9))
os.makedirs(SC + "reg", exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
CHR = {"15": 102531392, "16": 90354753, "20": 63025520, "21": 48129895}
def get_idx(ch):
    t = SC + "idx/kg%s.tbi" % ch
    if not os.path.exists(t):
        tmp = t + ".%d" % os.getpid(); open(tmp, "wb").write(gzip.decompress(L.http(L.KG % ch + ".tbi", tag="index_kg" + ch))); os.replace(tmp, t)
    return L.parse_tbi(open(t, "rb").read())
def info(f7, key):
    i = f7.find(b";" + key + b"=")
    if i < 0: return None
    j = f7.find(b";", i + 1); return f7[i + len(key) + 2: j if j > 0 else None]
def worker(args):
    ch, beg, end, it, ina, ilw = args; fn = SC + "reg/%s_%d.npz" % (ch, beg)
    if os.path.exists(fn): return fn, "exists"
    try:
        refs = get_idx(ch); v0, lin = L.start_voff(refs, ch, beg, end); pos = []; T = []; oN = []; oL = []; anc = []; der = []; hc = []; n_all = 0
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
                n_all += 1; aa = info(b";" + f[7], b"AA")
                if not aa: continue
                aa = aa[:1]
                if aa.upper() not in (f[3], f[4]): continue
                g = np.frombuffer(f[9], dtype=np.uint8)
                if len(g) < 4 * 2504 - 1: continue
                flip = aa.upper() != f[3]; dv = 48 if flip else 49     # derived allele code ('0' if ALT is ancestral)
                t = np.empty(2 * len(it), np.uint8); t[0::2] = g[4 * it] == dv; t[1::2] = g[4 * it + 2] == dv
                on = bool((g[4 * ina] == dv).any() or (g[4 * ina + 2] == dv).any()); ol = bool((g[4 * ilw] == dv).any() or (g[4 * ilw + 2] == dv).any())
                if not t.any() and not on: continue
                pos.append(p); T.append(np.packbits(t)); oN.append(on); oL.append(ol); anc.append(aa.upper().decode()); der.append((f[3] if flip else f[4]).decode()); hc.append(aa.isupper())
        np.savez_compressed(fn, pos=np.array(pos, np.int32), T=(np.array(T, np.uint8) if T else np.zeros((0, (2 * len(it) + 7) // 8), np.uint8)), outNA=np.array(oN, bool), outLWK=np.array(oL, bool),
                            anc=np.array(anc), der=np.array(der), hiconf=np.array(hc, bool), n_all=n_all, beg=beg, end=end, ch=ch)
        return fn, "ok %d sites" % len(pos)
    except L.BudgetStop: return fn, "BUDGET"
    except Exception as e: return fn, "ERR %r" % (e,)
if __name__ == "__main__":
    from multiprocessing import Pool
    pan = [l.rstrip("\n").split("\t") for l in open(SC + "panel.txt")][1:]
    hdr = open("/workspace/ghost-dna/followup/stageJ/scratch/kg_header.txt").read().strip().split("\t"); col = {s: j - 9 for j, s in enumerate(hdr)}
    yri = [p[0] for p in pan if p[1] == "YRI"][:10]; gwd = [p[0] for p in pan if p[1] == "GWD"][:10]
    tg = yri + gwd; open(SC + "targets.txt", "w").write("\n".join(tg))
    it = np.array([col[s] for s in tg]); ina = np.array([col[p[0]] for p in pan if p[2] in ("EUR", "EAS")]); ilw = np.array([col[p[0]] for p in pan if p[1] == "LWK"])
    jobs = []
    for ch, n in CHR.items():
        for b in range(0, n, 5000000):
            if os.path.exists(SC + "reg/%s_%d.npz" % (ch, b)): continue
            jobs += [(ch, c, min(c + 1000000, n), it, ina, ilw) for c in range(b, min(b + 5000000, n), 1000000)]   # 1-Mb jobs keep worker RAM < 1 GB
    print(len(jobs), "jobs, outgroup NA", len(ina), "LWK", len(ilw), flush=True); bad = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for n, (fn, st) in enumerate(pool.imap_unordered(worker, jobs), 1):
            print(n, os.path.basename(fn), st, "used %.3f GB" % (L.used() / 1e9), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
