# Stage L2 pass 2 (UNTESTED-HYPOTHESIS WORK): Vindija33.19 and Altai Denisova genotypes (Pruefer 2017 snpAD re-calls, MPI-EVA) over the selected deep 10-kb windows only.
# Stores, per window, the number of archaic alleles equal to the region file's REF and ALT bases (-1 = no call).
import sys, os, json, gzip, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import lib_L2 as LB
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
L.LOG = LB.LD + "bytes_L2.log"; L.LIMIT = float(os.environ.get("L2_LIMIT", 2.0e9)); SC = LB.SC
DEN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
os.makedirs(SC + "win", exist_ok=True)
def idx(tag, U, ch):
    t = SC + "idx/%s%s.tbi" % (tag, ch)
    if not os.path.exists(t):
        tmp = t + ".%d" % os.getpid(); open(tmp, "wb").write(gzip.decompress(L.http(U % ch + ".tbi", tag="index_%s%s" % (tag, ch)))); os.replace(tmp, t)
    return L.parse_tbi(open(t, "rb").read())
def arch_counts(U, tag, ch, beg, end, pos, ref, alt):
    cr = np.full(len(pos), -1, np.int8); ca = np.full(len(pos), -1, np.int8); pi = {int(p): k for k, p in enumerate(pos)}
    v0, lin = L.start_voff(idx(tag, U, ch), ch, beg, end)
    if v0 is None: return cr, ca
    for l in L.fetch_until(U % ch, v0, lin, end, "%s_%s_%d" % (tag, ch, beg)).split(b"\n"):
        f = l.split(b"\t", 9)
        if len(f) < 10: continue
        try: p = int(f[1])
        except: continue
        if p <= beg: continue
        if p > end: break
        k = pi.get(p)
        if k is None: continue
        gt = f[9].split(b":", 1)[0].decode()
        if "." in gt: continue
        als = [f[3].decode()] + [y for y in f[4].decode().split(",") if y != "."]
        try: gg = [als[int(y)] for y in gt.replace("|", "/").split("/")]
        except: continue
        cr[k] = sum(g == str(ref[k]) for g in gg); ca[k] = sum(g == str(alt[k]) for g in gg)
    return cr, ca
def worker(x):
    ch, s0, fn_ = x["ch"], x["s0"], x["file"]; out = SC + "win/%s_%d.npz" % (ch, s0)
    if os.path.exists(out): return out, "exists"
    try:
        R = LB.region(SC + "reg/" + fn_); m = (R["pos"] >= s0) & (R["pos"] < s0 + 10000); pos, ref, alt = R["pos"][m], R["ref"][m], R["alt"][m]
        vr, va = arch_counts(L.VIN, "vin", ch, s0 - 1, s0 + 10000, pos, ref, alt); dr, da = arch_counts(DEN, "den", ch, s0 - 1, s0 + 10000, pos, ref, alt)
        np.savez_compressed(out, pos=pos, vr=vr, va=va, dr=dr, da=da); return out, "ok %d sites vin %d den %d" % (len(pos), int((va >= 0).sum()), int((da >= 0).sum()))
    except L.BudgetStop: return out, "BUDGET"
    except Exception as e: return out, "ERR %r" % (e,)
if __name__ == "__main__":
    from multiprocessing import Pool
    S = json.load(open(LB.LD + "results/stageL2_windows_selected.json"))["selected"]; print(len(S), "windows", flush=True); n = 0; bad = 0
    with Pool(int(os.environ.get("NPROC", 2))) as pool:
        for fn, st in pool.imap(worker, S):
            n += 1; print(n, len(S), os.path.basename(fn), st, "used %.3f GB" % (L.used() / 1e9), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
