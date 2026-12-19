# Stage N, Yoruba target (UNTESTED-HYPOTHESIS WORK): for the stage I/K Africa-private deep 10-kb windows, fetch 1000 Genomes phase 3 YRI haplotypes (+EUR/EAS AF, EPO ancestral allele; Auton 2015),
# and genotypes + GQ + depth of the Altai Neanderthal and the Altai Denisovan (snpAD re-calls, Pruefer 2017; same pipeline and mask as Vindija33.19). Derived from stageK/fetch_K.py (win mode).
import sys, os, gzip, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import fetch_I as FI
N = "/workspace/ghost-dna/followup/stageN/"; SC = N + "scratch/"; L.LOG = N + "bytes_N_yri.log"; L.LIMIT = float(os.environ.get("N_LIMIT", 0.45e9))
URLS = {"alt": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz", "den": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"}
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
os.makedirs(SC + "yri", exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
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
def worker(a):
    ch, s0, iy = a; beg, end = s0 - 1, s0 + 10000; fn = SC + "yri/%s_%d.npz" % (ch, s0)
    if os.path.exists(fn): return fn, "exists"
    try:
        if L.used() > L.LIMIT: return fn, "BUDGET"
        S = FI.seq(ch, beg - 1, end + 1); pos = []; H = []; eur = []; eas = []; cpg = []; der_ = []; flips = []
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
            pos.append(p); H.append(np.packbits(h)); eur.append(ea); eas.append(sa); cpg.append(c); der_.append(ref if flip else alt); flips.append(bool(flip))
        R = dict(pos=np.array(pos, np.int64), H=(np.array(H, np.uint8) if H else np.zeros((0, (2 * len(iy) + 7) // 8), np.uint8)), eur=np.array(eur), eas=np.array(eas), cpg=np.array(cpg, bool), flip=np.array(flips, bool), nhap=2 * len(iy))
        pi = {p: j for j, p in enumerate(pos)}; msg = []
        for tg in ("alt", "den"):
            arch = np.full(len(pos), -1, np.int8); gq = np.full(len(pos), -1, np.float32); dp = np.full(len(pos), -1, np.int16); nc = 0
            if pos:
                for p, f in stream(URLS[tg], idx(tg, URLS[tg], ch), ch, beg, end, "%s_%s_%d" % (tg, ch, s0)):
                    d = dict(zip(f[8].split(b":"), f[9].split(b":"))); gt = d.get(b"GT", b".").decode()
                    if "." in gt: continue
                    nc += 1; j = pi.get(p)
                    if j is None: continue
                    als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
                    try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
                    except: continue
                    dd = der_[j]; arch[j] = (gg[0] == dd) + (gg[1] == dd)
                    try: gq[j] = float(d.get(b"GQ", b"-1")); dp[j] = int(d.get(b"DP", b"-1"))
                    except: pass
            R[tg] = arch; R[tg + "_gq"] = gq; R[tg + "_dp"] = dp; R[tg + "_ncalled"] = nc; msg.append("%s %d/%d" % (tg, int((arch >= 0).sum()), len(pos)))
        np.savez_compressed(fn, **R); return fn, "ok %d sites " % len(pos) + " ".join(msg)
    except L.BudgetStop: return fn, "BUDGET"
    except Exception as e: return fn, "ERR %r" % (e,)
if __name__ == "__main__":
    from multiprocessing import Pool
    if not os.path.exists(SC + "panel.txt"): open(SC + "panel.txt", "wb").write(L.http(PANEL, tag="panel"))
    hf = SC + "kg_header.txt"
    if not os.path.exists(hf):
        buf = L.http(L.KG % "22", 0, 400000, tag="kg_header"); txt = b"".join(d for _, _, d in L.bgzf_iter2(buf))
        open(hf, "w").write([l for l in txt.split(b"\n") if l.startswith(b"#CHROM")][0].decode())
    hdr = open(hf).read().strip().split("\t"); col = {s: j - 9 for j, s in enumerate(hdr)}
    iy = np.array([col[l.split("\t")[0]] for l in open(SC + "panel.txt") if l.split("\t")[1] == "YRI" and l.split("\t")[0] in col])
    J = json.load(open(SC + "jobs.json"))["yri"]; lim = int(os.environ.get("NJOBS", len(J))); J = [(w["ch"], w["s0"], iy) for w in J[:lim]]
    print(len(J), "windows,", len(iy), "YRI", flush=True); n = 0; bad = 0
    with Pool(int(os.environ.get("NPROC", 1))) as pool:
        for fn, st in pool.imap(worker, J):
            n += 1; print(n, len(J), os.path.basename(fn), st, "used %.3f GB" % (L.used() / 1e9), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
