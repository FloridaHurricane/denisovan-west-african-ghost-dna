# Stage G fetch: stream only stage E shared (S) and control-pool (P) pieces from the open gnomAD HGDP+1KG phased haplotypes v2
# (Koenig et al. 2024, gs://gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2, hg38) and keep genotypes at the
# 79,981 stage E Vindija-derived sites (hg19, lifted with UCSC hg19ToHg38.over.chain). UNTESTED-HYPOTHESIS WORK.
import numpy as np, json, gzip, os, sys, time, pysam
from multiprocessing import Pool
G = "/workspace/ghost-dna/followup/stageG/"; SC = G + "scratch/"
URL = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
POPS = json.load(open(SC + "popmap.json")); ORDER = ["YRI", "Yoruba", "Mandenka", "Biaka", "Mbuti", "San"]
SAMPLES = [s for p in ORDER for s in POPS[p]]
HARD = float(os.environ.get("HARDSTOP_GB", 1.5)) * 1e9
def load_chain():
    B = {}
    with gzip.open(SC + "hg19ToHg38.over.chain.gz", "rt") as f:
        cur = None
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain":
                tn, ts, qn, qstr, qs = t[2], int(t[5]), t[7], t[9], int(t[10]); cur = (tn, qn, qstr); tp, qp = ts, qs; continue
            sz = int(t[0])
            if cur[2] == "+" and cur[0] == cur[1]: B.setdefault(cur[0], []).append((tp, qp, sz))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return {k: np.array(sorted(v)) for k, v in B.items()}
def lift(ch, pos1):
    b = CH["chr" + ch]; p0 = pos1 - 1; i = np.searchsorted(b[:, 0], p0, "right") - 1
    ok = (i >= 0) & (p0 < b[np.maximum(i, 0), 0] + b[np.maximum(i, 0), 2]); q = b[np.maximum(i, 0), 1] + (p0 - b[np.maximum(i, 0), 0]) + 1
    return np.where(ok, q, -1)
def netrx():
    return sum(int(l.split(":")[1].split()[0]) for l in open("/proc/net/dev").readlines()[2:] if not l.strip().startswith("lo:"))
def rchar():
    for l in open("/proc/self/io"):
        if l.startswith("rchar"): return int(l.split()[1])
def work(ch):
    t0 = time.time(); r0 = rchar(); m = SITE_CH == ch; idx = np.nonzero(m)[0]; p38 = H38[idx]; keep = p38 > 0; idx, p38 = idx[keep], p38[keep]
    o = np.argsort(p38); idx, p38 = idx[o], p38[o]
    res = {"idx": [], "pos38": [], "ac": [], "an": [], "ref": [], "alt": []}
    if len(idx) == 0: return ch, res, 0, 0.0
    f = pysam.VariantFile(URL % ch); f.subset_samples(SAMPLES); target = dict(zip(p38.tolist(), idx.tolist()))
    # regions: cluster sites with gaps <= 30 kb
    br = np.nonzero(np.diff(p38) > 30000)[0]; starts = np.r_[0, br + 1]; ends = np.r_[br, len(p38) - 1]
    for a, b in zip(starts, ends):
        for rec in f.fetch("chr" + ch, int(p38[a]) - 1, int(p38[b])):
            if rec.pos not in target or len(rec.alts or ()) != 1 or len(rec.ref) != 1 or len(rec.alts[0]) != 1: continue
            ac = []; an = []
            for p in ORDER:
                g = [x for s in POPS[p] for x in rec.samples[s]["GT"] if x is not None]; ac.append(sum(g)); an.append(len(g))
            res["idx"].append(target[rec.pos]); res["pos38"].append(rec.pos); res["ac"].append(ac); res["an"].append(an); res["ref"].append(rec.ref); res["alt"].append(rec.alts[0])
        if rchar() - r0 > HARD / 4: print("chunk hard stop", ch, flush=True); break
    return ch, res, rchar() - r0, time.time() - t0
E = "/workspace/ghost-dna/followup/stageE/results/"
B = np.load(E + "stageE_bins_hg19.npz"); V = np.load(E + "stageE_vindija_derived_sites_hg19.npz")
pc_ch = {}
for c, p in zip(B["chrom"], B["piece"]): pc_ch.setdefault(int(p), str(c))
SITE_CH = np.array([pc_ch[int(p)] for p in V["piece"]]); CH = load_chain(); H38 = np.zeros(len(SITE_CH), np.int64)
for c in np.unique(SITE_CH): mm = SITE_CH == c; H38[mm] = lift(c, V["pos"][mm].astype(np.int64))
import subprocess, threading, re
SEEN = {}; PIDS = set(); STOP = [False]
def sampler():
    while not STOP[0]:
        try:
            o = subprocess.run(["ss", "-tinpH", "state", "established"], capture_output=True, text=True, timeout=5).stdout.split("\n")
            cur = None
            for line in o:
                if not line.startswith(("	", " ")) and line.strip():
                    t = line.split(); pids = set(int(x) for x in re.findall(r"pid=(d+)", line)); cur = (t[2], t[3]) if pids & PIDS else None
                elif cur is not None:
                    m = re.search(r"bytes_received:(d+)", line)
                    if m: SEEN[cur] = max(SEEN.get(cur, 0), int(m.group(1)))
        except Exception: pass
        time.sleep(0.3)
def streamed(): return sum(SEEN.values())
if __name__ == "__main__":
    print("sites", len(H38), "lifted", int((H38 > 0).sum()), flush=True)
    chs = sorted(np.unique(SITE_CH).tolist(), key=lambda c: -int((SITE_CH == c).sum()))
    out = {k: [] for k in ("idx", "pos38", "ac", "an", "ref", "alt")}; tot = 0
    with Pool(int(os.environ.get("NPROC", 4))) as pool:
        PIDS.update(pp.pid for pp in pool._pool); threading.Thread(target=sampler, daemon=True).start()
        for ch, res, nb, el in pool.imap_unordered(work, chs):
            for k in out: out[k] += res[k]
            tot = streamed(); print("chr%s sites %d bytes %.3f GB %.0fs total %.3f GB" % (ch, len(res["idx"]), nb / 1e9, el, tot / 1e9), flush=True)
            open(G + "bytes_G.log", "a").write("chr%s\tss_bytes_received_cumulative\t%d\tsites\t%d\n" % (ch, tot, len(res["idx"])))
            if tot > HARD: print("HARD STOP at %.3f GB" % (tot / 1e9), flush=True); pool.terminate(); break
    time.sleep(1); STOP[0] = True; tot = streamed(); open(G + "bytes_G.log", "a").write("TOTAL\t%d\n" % tot)
    np.savez_compressed(G + "results/stageG_sites.npz", idx=np.array(out["idx"]), pos38=np.array(out["pos38"]), ac=np.array(out["ac"]), an=np.array(out["an"]),
                        ref=np.array(out["ref"]), alt=np.array(out["alt"]), pops=np.array(ORDER))
    print("FINISHED total GB %.3f" % (tot / 1e9), flush=True)
