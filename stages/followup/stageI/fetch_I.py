# Stage I streaming (UNTESTED-HYPOTHESIS WORK): per region, YRI phased haplotypes at YRI-polymorphic, high-confidence-ancestral biallelic SNPs
# (1000 Genomes phase 3 v5b, hg19; ancestral allele = INFO AA from the Ensembl EPO 6-primate alignment, uppercase = high confidence), EUR/EAS derived-allele
# frequencies (INFO), Vindija33.19 genotypes (Prufer et al. 2017; MPI EVA), and CpG context from the UCSC hg19 sequence API.
import sys, os, gzip, json, random, subprocess, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
I = "/workspace/ghost-dna/followup/stageI/"; SC = I + "scratch/"; L.LOG = I + "bytes_I.log"; L.LIMIT = float(os.environ.get("I_LIMIT", 4.0e9))
os.makedirs(SC + "reg", exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
def get_idx(ch):
    refs = {}
    for tag, U in (("kg", L.KG), ("vin", L.VIN)):
        t = SC + "idx/%s%s.tbi" % (tag, ch)
        if not os.path.exists(t):
            tmp = t + ".%d" % os.getpid(); open(tmp, "wb").write(gzip.decompress(L.http(U % ch + ".tbi", tag="index_" + tag + ch))); os.replace(tmp, t)
        refs[tag] = L.parse_tbi(open(t, "rb").read())
    return refs
def seq(ch, s0, s1):
    out = []
    for a in range(s0, s1, 500000):
        b = min(s1, a + 500000); u = "https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr%s;start=%d;end=%d" % (ch, a, b)
        txt = L.http(u, tag="ucsc_%s_%d" % (ch, a)); out.append(json.loads(txt)["dna"])
    return "".join(out).upper()
def info(f7, key):
    i = f7.find(b";" + key + b"=")
    if i < 0: return None
    j = f7.find(b";", i + 1); return f7[i + len(key) + 2: j if j > 0 else None]
def worker(args):
    ch, beg, end, cls, iy = args
    fn = SC + "reg/%s_%s_%d_%d.npz" % (cls, ch, beg, end)
    if os.path.exists(fn): return fn, "exists"
    try:
        refs = get_idx(ch); S = seq(ch, beg - 1, end + 1)
        v0, lin = L.start_voff(refs["kg"], ch, beg, end); pos = []; H = []; eur = []; eas = []; cpg = []; der_ = []; n_all = 0; n_hc = 0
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
                if not aa.isupper() or aa not in (f[3], f[4]): continue
                n_hc += 1
                g = np.frombuffer(f[9], dtype=np.uint8)
                if len(g) < 4 * 2504 - 1: continue
                h = np.empty(2 * len(iy), np.uint8); h[0::2] = g[4 * iy] - 48; h[1::2] = g[4 * iy + 2] - 48
                flip = aa != f[3]          # derived = ALT if ancestral == REF
                if flip: h = 1 - h
                d = int(h.sum())
                if d == 0 or d == len(h): continue
                ea = info(b";" + f[7], b"EUR_AF"); sa = info(b";" + f[7], b"EAS_AF")
                ea = float(ea.split(b",")[0]) if ea else np.nan; sa = float(sa.split(b",")[0]) if sa else np.nan
                if flip: ea, sa = 1 - ea, 1 - sa
                i = p - beg; b0 = S[i]; pr = S[i - 1]; nx = S[i + 1]; alt = f[4].decode(); ref = f[3].decode()
                c = (b0 == "C" and nx == "G") or (b0 == "G" and pr == "C") or (alt == "C" and nx == "G") or (alt == "G" and pr == "C")
                pos.append(p); H.append(np.packbits(h)); eur.append(ea); eas.append(sa); cpg.append(c); der_.append(ref if flip else alt)
        arch = np.full(len(pos), -1, np.int8); n_vc = 0
        if ch in refs["vin"] and pos:
            v1, vl = L.start_voff(refs["vin"], ch, beg, end)
            if v1 is not None:
                vt = L.fetch_until(L.VIN % ch, v1, vl, end, "vin_%s_%d" % (ch, beg)); pi = {p: j for j, p in enumerate(pos)}
                for l in vt.split(b"\n"):
                    f = l.split(b"\t", 10)
                    if len(f) < 10: continue
                    try: p = int(f[1])
                    except: continue
                    if p <= beg: continue
                    if p > end: break
                    gt = f[9].split(b":", 1)[0].decode()
                    if "." in gt: continue
                    n_vc += 1; j = pi.get(p)
                    if j is None: continue
                    als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
                    try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
                    except: continue
                    d = der_[j]; arch[j] = (gg[0] == d) + (gg[1] == d)
        np.savez_compressed(fn, pos=np.array(pos, np.int64), H=(np.array(H, np.uint8) if H else np.zeros((0, (2 * len(iy) + 7) // 8), np.uint8)), eur=np.array(eur), eas=np.array(eas), cpg=np.array(cpg, bool),
                            arch=arch, n_all=n_all, n_hc=n_hc, n_vc=n_vc, beg=beg, end=end, ch=ch, cls=cls, nhap=2 * len(iy))
        return fn, "ok %d sites, vindija called %d" % (len(pos), int((arch >= 0).sum()))
    except L.BudgetStop: return fn, "BUDGET"
    except Exception as e: return fn, "ERR %r" % (e,)
def jobs():
    J = []
    for l in open("/workspace/ghost-dna/followup/stageE/results/S_units_confidence.tsv"):
        f = l.split("\t")
        if f[0].startswith("chr") and f[1].isdigit(): J.append((f[0][3:], int(f[1]), int(f[2]), "S"))
    CL = {1: 249250621, 2: 243199373, 3: 198022430, 4: 191154276, 5: 180915260, 6: 171115067, 7: 159138663, 8: 146364022, 9: 141213431, 10: 135534747, 11: 135006516, 12: 133851895, 13: 115169878, 14: 107349540, 15: 102531392, 16: 90354753, 17: 81195210, 18: 78077248, 19: 59128983, 20: 63025520, 21: 48129895, 22: 51304566}
    rng = random.Random(11); tot = sum(CL.values()); blocks = []; NB = int(os.environ.get("NSCAN", 60))
    while len(blocks) < NB:
        x = rng.randrange(tot); c = 1
        while x >= CL[c]: x -= CL[c]; c += 1
        s = (x // 1000000) * 1000000
        if s < 5e6 or s + 1e6 > CL[c] - 5e6: continue
        if any(j[0] == str(c) and j[1] < s + 1.1e6 and j[2] > s - 1e5 for j in J + blocks): continue
        blocks.append((str(c), s, s + 1000000, "X"))
    return J + blocks
if __name__ == "__main__":
    from multiprocessing import Pool
    hdr = None
    names = [l.split("\t")[0] for l in open(SC + "panel.txt") if l.split("\t")[1] == "YRI"]
    # sample columns: read header from the chr22 VCF header (cached)
    hf = SC + "kg_header.txt"
    if not os.path.exists(hf):
        refs = get_idx("22"); buf = L.http(L.KG % "22", 0, 400000, tag="kg_header")
        txt = b"".join(d for _, _, d in L.bgzf_iter2(buf)); h = [l for l in txt.split(b"\n") if l.startswith(b"#CHROM")][0].decode(); open(hf, "w").write(h)
    hdr = open(hf).read().strip().split("\t"); col = {s: j - 9 for j, s in enumerate(hdr)}; iy = np.array([col[s] for s in names])
    J = jobs(); lim = int(os.environ.get("NJOB", len(J))); J = J[:lim]; print(len(J), "jobs;", sum(j[2] - j[1] for j in J) / 1e6, "Mb", flush=True)
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        n = 0; bad = 0
        for fn, st in pool.imap_unordered(worker, [j + (iy,) for j in J]):
            n += 1; print(n, os.path.basename(fn), st, "used %.3f GB" % (L.used() / 1e9), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
