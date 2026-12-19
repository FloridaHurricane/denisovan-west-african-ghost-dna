# Stage T fetch (UNTESTED-HYPOTHESIS WORK): narrow-region streaming for the chr10:66.4-66.6 Mb (hg19) cluster and two comparison windows.
# 1000 Genomes phase 3 v5b (all 2,504 samples; phased; ancestral allele = INFO AA from Ensembl EPO, uppercase only), Altai Neanderthal / Vindija 33.19 / Altai Denisovan snpAD VCFs (Pruefer 2017; MPI-EVA).
import sys, os, gzip, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import fetch_I as FI
T = "/workspace/ghost-dna/followup/stageT/"; SC = T + "scratch/"; L.LOG = T + "bytes_T.log"; L.LIMIT = float(os.environ.get("T_LIMIT", 0.20e9))
PANEL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
URLS = {"alt": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz", "vin": L.VIN, "den": "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"}
REGIONS = {"chr10_main": ("10", 66300000, 66620000), "chr1_153": ("1", 153430000, 153510000), "chr10_122": ("10", 122380000, 122460000)}
def idx(tag, U, ch):
    t = SC + "idx/%s%s.tbi" % (tag, ch)
    if not os.path.exists(t): open(t, "wb").write(gzip.decompress(L.http(U % ch + ".tbi", tag="index_%s%s" % (tag, ch))))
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
def region(name):
    ch, beg, end = REGIONS[name]; fn = SC + "reg/%s.npz" % name
    if os.path.exists(fn): return fn, "exists"
    S = FI.seq(ch, beg - 1, end + 1); pos = []; H = []; der = []; ref_ = []; alt_ = []; cpg = []
    for p, f in stream(L.KG, idx("kg", L.KG, ch), ch, beg, end, "kg_" + name):
        if len(f[3]) != 1 or len(f[4]) != 1 or b"VT=SNP" not in f[7]: continue
        aa = FI.info(b";" + f[7], b"AA")
        if not aa: continue
        aa = aa[:1]
        if not aa.isupper() or aa not in (f[3], f[4]): continue
        g = np.frombuffer(f[9], dtype=np.uint8)
        if len(g) < 4 * 2504 - 1: continue
        h = np.empty(2 * 2504, np.uint8); h[0::2] = g[0::4][:2504] - 48; h[1::2] = g[2::4][:2504] - 48
        flip = aa != f[3]
        if flip: h = 1 - h
        d = int(h.sum())
        if d == 0 or d == len(h): continue
        i = p - (beg - 1); b0 = S[i]; pr = S[i - 1]; nx = S[i + 1]; alt = f[4].decode(); ref = f[3].decode()
        c = (b0 == "C" and nx == "G") or (b0 == "G" and pr == "C") or (alt == "C" and nx == "G") or (alt == "G" and pr == "C")
        pos.append(p); H.append(np.packbits(h)); der.append(ref if flip else alt); ref_.append(ref); alt_.append(alt); cpg.append(c)
    R = dict(pos=np.array(pos, np.int64), H=np.array(H, np.uint8), der=np.array(der), ref=np.array(ref_), alt=np.array(alt_), cpg=np.array(cpg, bool), nhap=2 * 2504)
    pi = {p: j for j, p in enumerate(pos)}; msg = []
    for tg in ("alt", "vin", "den"):
        arch = np.full(len(pos), -1, np.int8); gq = np.full(len(pos), -1, np.float32); dp = np.full(len(pos), -1, np.int16); nrec = 0; recs = []
        for p, f in stream(URLS[tg], idx(tg, URLS[tg], ch), ch, beg, end, "%s_%s" % (tg, name)):
            d = dict(zip(f[8].split(b":"), f[9].split(b":"))); gt = d.get(b"GT", b".").decode()
            if "." in gt: continue
            nrec += 1; j = pi.get(p)
            if j is None: continue
            als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
            try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
            except: continue
            arch[j] = (gg[0] == der[j]) + (gg[1] == der[j])
            try: gq[j] = float(d.get(b"GQ", b"-1")); dp[j] = int(d.get(b"DP", b"-1"))
            except: pass
        R[tg] = arch; R[tg + "_gq"] = gq; R[tg + "_dp"] = dp; R[tg + "_nrec"] = nrec; msg.append("%s %d/%d (records %d)" % (tg, int((arch >= 0).sum()), len(pos), nrec))
    np.savez_compressed(fn, **R); return fn, "ok %d sites; " % len(pos) + "; ".join(msg)
if __name__ == "__main__":
    os.makedirs(SC + "reg", exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
    if not os.path.exists(SC + "panel.txt"): open(SC + "panel.txt", "wb").write(L.http(PANEL, tag="panel"))
    if len(sys.argv) > 1 and sys.argv[1] == "est":
        for nm, (ch, beg, end) in REGIONS.items():
            print(nm, {t: round(L.est_bytes(idx(t, U, ch), ch, beg, end) / 1e6, 1) for t, U in (("kg", L.KG), *URLS.items())}, "MB est", flush=True)
        print("index+panel bytes so far %.2f MB" % (L.used() / 1e6)); sys.exit()
    for nm in sys.argv[1:]:
        print(nm, region(nm), "used %.1f MB" % (L.used() / 1e6), flush=True)
