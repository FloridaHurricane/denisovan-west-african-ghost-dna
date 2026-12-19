# Stage K streaming (UNTESTED-HYPOTHESIS WORK). Archaic reference = Altai Denisovan (Meyer et al. 2012 Science 338:222; snpAD re-call of
# Pruefer et al. 2017 Science 358:655, same pipeline/filters as Vindija33.19: https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/), hg19.
# mode "win": stage I kept 10-kb sub-windows -> 1000 Genomes phase 3 YRI haplotypes (+EUR/EAS AF, EPO AA, CpG) and Denisova genotypes.
# mode "piece": stage E pieces (TRACE shared_all6 units S + random control pool P) -> Denisova genotype at every stage H 1KG site, + called count per 1-kb bin.
import sys, os, gzip, json, random, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import fetch_I as FI
K = "/workspace/ghost-dna/followup/stageK2/"; SC = K + "scratch/"; L.LOG = K + "bytes_K2.log"; L.LIMIT = float(os.environ.get("K_LIMIT", 1.45e9))
DEN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
os.makedirs(SC + "win", exist_ok=True); os.makedirs(SC + "piece", exist_ok=True)
def idx(tag, U, ch):
    t = SC + "idx/%s%s.tbi" % (tag, ch)
    if not os.path.exists(t):
        tmp = t + ".%d" % os.getpid(); open(tmp, "wb").write(gzip.decompress(L.http(U % ch + ".tbi", tag="index_%s%s" % (tag, ch)))); os.replace(tmp, t)
    return L.parse_tbi(open(t, "rb").read())
def stream(U, refs, ch, beg, end, tag):
    v0, lin = L.start_voff(refs, ch, beg, end)
    if v0 is None: return []
    out = []
    for l in L.fetch_until(U % ch, v0, lin, end, tag).split(b"\n"):
        f = l.split(b"\t", 9)
        if len(f) < 10: continue
        try: p = int(f[1])
        except: continue
        if p <= beg: continue
        if p > end: break
        out.append((p, f))
    return out
def den_gt(f):
    gt = f[9].split(b":", 1)[0].decode()
    if "." in gt: return None
    als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
    try: return [als[int(x)] for x in gt.replace("|", "/").split("/")]
    except: return None
def win_worker(a):
    ch, s0, iy = a; beg, end = s0 - 1, s0 + 10000; fn = SC + "win/%s_%d.npz" % (ch, s0)
    if os.path.exists(fn): return fn, "exists"
    try:
        S = FI.seq(ch, beg - 1, end + 1); pos = []; H = []; eur = []; eas = []; cpg = []; der_ = []
        for p, f in stream(L.KG, idx("kg", L.KG, ch), ch, beg, end, "kg_%s_%d" % (ch, s0)):
            if len(f[3]) != 1 or len(f[4]) != 1 or b"VT=SNP" not in f[7]: continue
            aa = FI.info(b";" + f[7], b"AA")
            if not aa: continue
            aa = aa[:1]
            if not aa.isupper() or aa not in (f[3], f[4]): continue
            g = np.frombuffer(f[9], dtype=np.uint8)
            if len(g) < 4 * 2504 - 1: continue
            h = np.empty(2 * len(iy), np.uint8); h[0::2] = g[4 * iy] - 48; h[1::2] = g[4 * iy + 2] - 48
            flip = aa != f[3]
            if flip: h = 1 - h
            d = int(h.sum())
            if d == 0 or d == len(h): continue
            ea = FI.info(b";" + f[7], b"EUR_AF"); sa = FI.info(b";" + f[7], b"EAS_AF")
            ea = float(ea.split(b",")[0]) if ea else np.nan; sa = float(sa.split(b",")[0]) if sa else np.nan
            if flip: ea, sa = 1 - ea, 1 - sa
            i = p - beg; b0 = S[i]; pr = S[i - 1]; nx = S[i + 1]; alt = f[4].decode(); ref = f[3].decode()
            c = (b0 == "C" and nx == "G") or (b0 == "G" and pr == "C") or (alt == "C" and nx == "G") or (alt == "G" and pr == "C")
            pos.append(p); H.append(np.packbits(h)); eur.append(ea); eas.append(sa); cpg.append(c); der_.append(ref if flip else alt)
        arch = np.full(len(pos), -1, np.int8); pi = {p: j for j, p in enumerate(pos)}; n_dc = 0
        if pos:
            for p, f in stream(DEN, idx("den", DEN, ch), ch, beg, end, "den_%s_%d" % (ch, s0)):
                gg = den_gt(f)
                if gg is None: continue
                n_dc += 1; j = pi.get(p)
                if j is None: continue
                d = der_[j]; arch[j] = (gg[0] == d) + (gg[1] == d)      # DERIVED-allele count (missing stays -1)
        np.savez_compressed(fn, pos=np.array(pos, np.int64), H=(np.array(H, np.uint8) if H else np.zeros((0, (2 * len(iy) + 7) // 8), np.uint8)), eur=np.array(eur), eas=np.array(eas),
                            cpg=np.array(cpg, bool), arch=arch, n_dc=n_dc, nhap=2 * len(iy))
        return fn, "ok %d sites, den called %d" % (len(pos), int((arch >= 0).sum()))
    except L.BudgetStop: return fn, "BUDGET"
    except Exception as e: return fn, "ERR %r" % (e,)
S1 = None
def piece_worker(a):
    pc, ch, b0, b1 = a; fn = SC + "piece/%d.npz" % pc
    if os.path.exists(fn): return fn, "exists"
    try:
        m = S1["piece"] == pc; spos = S1["pos"][m]; pi = {int(p): j for j, p in enumerate(spos)}
        dg = np.full((len(spos), 2), -1, np.int8); nb = (b1 - b0) // 1000; called = np.zeros(nb, np.int32)
        for p, f in stream(DEN, idx("den", DEN, ch), ch, b0, b1, "denP_%d" % pc):
            gg = den_gt(f)
            if gg is None: continue
            k = (p - 1 - b0) // 1000
            if 0 <= k < nb: called[k] += 1
            j = pi.get(p)
            if j is not None: dg[j] = ["ACGT".find(x) if len(x) == 1 else -2 for x in gg]
        np.savez_compressed(fn, pos=spos, dg=dg, called=called, b0=b0)
        return fn, "ok %d sites called %d" % (len(spos), int((dg[:, 0] >= 0).sum()))
    except L.BudgetStop: return fn, "BUDGET"
    except Exception as e: return fn, "ERR %r" % (e,)
def init_piece():
    global S1; S1 = np.load("/workspace/ghost-dna/followup/stageH/results/stageH_1kg_sites.npz")
if __name__ == "__main__":
    from multiprocessing import Pool
    mode = sys.argv[1]; NP = int(os.environ.get("NPROC", 3))
    if mode == "win":
        if not os.path.exists(SC + "panel.txt"): open(SC + "panel.txt", "wb").write(L.http(PANEL, tag="panel"))
        hf = SC + "kg_header.txt"
        if not os.path.exists(hf):
            buf = L.http(L.KG % "22", 0, 400000, tag="kg_header"); txt = b"".join(d for _, _, d in L.bgzf_iter2(buf))
            open(hf, "w").write([l for l in txt.split(b"\n") if l.startswith(b"#CHROM")][0].decode())
        hdr = open(hf).read().strip().split("\t"); col = {s: j - 9 for j, s in enumerate(hdr)}
        iy = np.array([col[l.split("\t")[0]] for l in open(SC + "panel.txt") if l.split("\t")[1] == "YRI" and l.split("\t")[0] in col])
        keep = json.load(open(SC + "keep_windows.json"))["keep"]; J = sorted({(w["ch"], w["s0"]) for w in keep}); J = [(c, s, iy) for c, s in J]; init = None
        print(len(J), "windows,", len(iy), "YRI", flush=True); fn_ = win_worker
    else:
        B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz"); pc = {}
        for p, c, s, k in zip(B["piece"], B["chrom"], B["bin_start"], B["cls"]):
            x = pc.setdefault(int(p), [str(c), int(s), int(s) + 1000, str(k)]); x[1] = min(x[1], int(s)); x[2] = max(x[2], int(s) + 1000)
        Sp = [p for p, v in pc.items() if v[3] == "S"]; Pp = [p for p, v in pc.items() if v[3] == "P"]; random.Random(20261217).shuffle(Pp)
        J = [(p, pc[p][0], pc[p][1], pc[p][2]) for p in Sp + Pp]; init = init_piece; fn_ = piece_worker
        print(len(Sp), "S pieces,", len(Pp), "P pieces (random order, seed 20261217)", flush=True)
    n = 0; bad = 0
    with Pool(NP, initializer=init) as pool:
        for fn, st in pool.imap(fn_, J):
            n += 1; print(n, len(J), os.path.basename(fn), st, "used %.3f GB" % (L.used() / 1e9), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
