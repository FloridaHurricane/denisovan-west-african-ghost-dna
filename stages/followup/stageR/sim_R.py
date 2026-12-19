# Stage R part 2 (UNTESTED-HYPOTHESIS WORK): concentration null. Re-simulate stage P baselines (no TRACE caller needed) and keep per-window Vindija/Denisova counts
# in Africa-private windows, to ask how often single-ghost-group models concentrate the positive Vindija-minus-Denisova signal in a few windows. Seeds md5("R|model|config").
import sys, os, json, hashlib, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageP"); import sim_P as S
S.trace_like = lambda tm, MINBR=None: np.zeros(int(S.SI.CH // 1000), bool)     # caller not needed here
OUT = "/workspace/ghost-dna/followup/stageR/scratch/sim/"
CFG = [("COUS", "d0_h0", dict(fd=0.0, fh=0.0)), ("A1_Ragsdale2023_merger", "d0_h0", dict(fd=0.0, fh=0.0)), ("COUS", "d2_h1", dict(fd=0.02, fh=0.01)), ("COUS", "d5_h3", dict(fd=0.05, fh=0.03)),
       ("COUS5", "d0_h0", dict(fd=0.0, fh=0.0)), ("COUS", "kuhl2_d0", dict(fd=0.0, fh=0.0, kuhl=True))]
def job(a):
    (m, name, p), r = a; f_ = OUT + "%s__%s_%03d.json" % (m, name, r)
    if os.path.exists(f_): return m, name, r, "exists"
    seed = (int(hashlib.md5(("R|%s|%s" % (m, name)).encode()).hexdigest()[:6], 16) * 1000 + r) % 2000000000 + 1
    try: rows, pis, sf = S.chunk(m, p, seed)
    except Exception as e: return m, name, r, "ERR " + repr(e)[:200]
    keep = [dict(dxy=w["dxy"], mn=w["minor_nonafr"], vin=w["vin"], den=w["den"]) for w in rows if w["vin"] is not None]
    json.dump(dict(rows=keep, pi_sum=pis, bp=S.SI.CH), open(f_ + ".tmp", "w")); os.replace(f_ + ".tmp", f_); return m, name, r, "ok %d" % len(keep)
if __name__ == "__main__":
    from multiprocessing import Pool
    os.makedirs(OUT, exist_ok=True); r0, r1 = int(sys.argv[1]), int(sys.argv[2]); J = [(c, r) for r in range(r0, r1) for c in CFG]; n = bad = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        for res in pool.imap_unordered(job, J):
            n += 1; print(n, len(J), *res, flush=True)
            if res[3].startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
