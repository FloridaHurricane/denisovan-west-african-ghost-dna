# Stage I2b: split stage I Africa-private deep windows into pan-African vs West-Africa-only (UNTESTED-HYPOTHESIS WORK).
# Re-streams only the kept 10-kb sub-windows: 1000 Genomes phase 3 (YRI to redo the identical clade split; LWK for presence), and, at <=6 clade-diagnostic sites per
# window, HGDP San + Mbuti from the open gnomAD HGDP+1KG phased v2 BCFs (hg38, positions lifted with the UCSC hg19ToHg38 chain).
import sys, os, json, gzip, numpy as np, pysam
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import fetch_I as FI; import pol_I as P
L = FI.L; I = "/workspace/ghost-dna/followup/stageI/"; JS = "/workspace/ghost-dna/followup/stageJ/scratch/"; L.LOG = I + "bytes_I2.log"; L.LIMIT = 0.15e9
FI.SC = JS + "i2/"; os.makedirs(FI.SC + "idx", exist_ok=True)
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist
pan = [l.rstrip("\n").split("\t") for l in open(JS + "panel.txt")][1:]; hdr = open(JS + "kg_header.txt").read().strip().split("\t"); col = {s: j - 9 for j, s in enumerate(hdr)}
iy = np.array([col[p[0]] for p in pan if p[1] == "YRI"]); il = np.array([col[p[0]] for p in pan if p[1] == "LWK"])
SM_ = json.load(open(JS + "san_mbuti.json")); SAMP = SM_["San"] + SM_["Mbuti"]
URL = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
CSI = "/workspace/ghost-dna/followup/stageH/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf.csi"
def load_chain():
    B = {}
    with gzip.open(JS + "hg19ToHg38.over.chain.gz", "rt") as f:
        cur = None
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain": cur = (t[2], t[7], t[9]); tp, qp = int(t[5]), int(t[10]); continue
            sz = int(t[0])
            if cur[2] == "+" and cur[0] == cur[1]: B.setdefault(cur[0], []).append((tp, qp, sz))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return {k: np.array(sorted(v)) for k, v in B.items()}
CH = load_chain()
def lift(ch, p1):
    b = CH["chr" + ch]; p0 = p1 - 1; i = np.searchsorted(b[:, 0], p0, "right") - 1
    if i < 0 or p0 >= b[i, 0] + b[i, 2]: return -1
    return int(b[i, 1] + (p0 - b[i, 0]) + 1)
def rchar():
    for l in open("/proc/self/io"):
        if l.startswith("rchar"): return int(l.split()[1])
def kg(ch, beg, end):
    refs = FI.get_idx(ch)["kg"]; S = FI.seq(ch, beg - 1, end + 1); v0, lin = L.start_voff(refs, ch, beg, end); out = []
    if v0 is None: return out
    for l in L.fetch_until(L.KG % ch, v0, lin, end, "kg_%s_%d" % (ch, beg)).split(b"\n"):
        f = l.split(b"\t", 9)
        if len(f) < 10: continue
        try: p = int(f[1])
        except: continue
        if p <= beg: continue
        if p > end: break
        if len(f[3]) != 1 or len(f[4]) != 1 or b"VT=SNP" not in f[7]: continue
        aa = FI.info(b";" + f[7], b"AA")
        if not aa: continue
        aa = aa[:1]
        if not aa.isupper() or aa not in (f[3], f[4]): continue
        g = np.frombuffer(f[9], dtype=np.uint8); flip = aa != f[3]; dv = 48 if flip else 49
        h = np.empty(2 * len(iy), np.uint8); h[0::2] = g[4 * iy] == dv; h[1::2] = g[4 * iy + 2] == dv
        d = int(h.sum())
        if d == 0 or d == len(h): continue
        i = p - beg; b0, pr, nx = S[i], S[i - 1], S[i + 1]; alt, ref = f[4].decode(), f[3].decode()
        if (b0 == "C" and nx == "G") or (b0 == "G" and pr == "C") or (alt == "C" and nx == "G") or (alt == "G" and pr == "C"): continue
        fl = float(((g[4 * il] == dv).sum() + (g[4 * il + 2] == dv).sum()) / (2 * len(il)))
        out.append((p, h, fl, ref if flip else alt, ref, alt))
    return out
R = json.load(open(I + "results/stageI_real_windows.json")); pig = R["pi_genome"]; rows = R["windows"]
thr = np.percentile([r["dxy"] / pig for r in rows if r["cls"] == "X"], 50)
W = [r for r in rows if r["cls"] == "X" and r["minor_nonafr"] < 0.01 and r["dxy"] / pig >= thr]
res = []; r0 = rchar(); vf = {}
for k, w in enumerate(W):
    ch, s0 = w["ch"], w["s0"]; sites = kg(ch, s0 - 1, s0 + P.SUB - 1)
    if len(sites) < 10: res.append(dict(w, i2="fail_sites")); continue
    H = np.array([s[1] for s in sites]); X = H.T.astype(np.float32); lab = fcluster(linkage(pdist(X, "cityblock"), "average"), 2, "maxclust")
    c1 = lab == 1; mn, mj = (c1, ~c1) if c1.sum() <= (~c1).sum() else (~c1, c1)
    fmin = H[:, mn].mean(1); fmaj = H[:, mj].mean(1); diag = ((fmin >= P.HI) & (fmaj <= P.LO)) | ((fmaj >= P.HI) & (fmin <= P.LO))
    match = int(mn.sum()) == w["nmin"] and int(diag.sum()) == w["ndiag"]
    di = np.nonzero(diag)[0]; minder = fmin[di] >= P.HI; fl = np.array([sites[j][2] for j in di]); lwk = float(np.mean(np.where(minder, fl, 1 - fl)))
    # San + Mbuti at <= 6 diagnostic sites
    pick = di[np.linspace(0, len(di) - 1, min(6, len(di))).astype(int)]; smf = []
    if ch not in vf: vf[ch] = pysam.VariantFile(URL % ch, index_filename=CSI % ch); vf[ch].subset_samples([s for s in SAMP if s in vf[ch].header.samples])
    for j in pick:
        p38 = lift(ch, sites[j][0])
        if p38 < 0: continue
        der, ref, alt = sites[j][3], sites[j][4], sites[j][5]; md = fmin[j] >= P.HI
        for rec in vf[ch].fetch("chr" + ch, p38 - 1, p38):
            if rec.pos != p38 or rec.ref != ref or rec.alts is None or len(rec.alts) != 1 or rec.alts[0] != alt: continue
            gt = [a for s in rec.samples.values() for a in s["GT"] if a is not None]; dv = 1 if der == alt else 0
            fd = np.mean([a == dv for a in gt]) if gt else np.nan; smf.append(fd if md else 1 - fd)
    sm = float(np.nanmean(smf)) if smf else np.nan
    res.append(dict(w, i2="ok", i2_match=match, lwk_minor=lwk, sanmbuti_minor=sm, sanmbuti_sites=len(smf)))
    if k % 10 == 0: print(k, len(W), "match", match, "lwk %.3f sm %s" % (lwk, sm), "kg bytes %.3f GB" % (L.used() / 1e9), "htslib rchar %.3f GB" % ((rchar() - r0) / 1e9), flush=True)
json.dump(dict(windows=res, kg_bytes=L.used(), htslib_rchar=rchar() - r0, n_san_mbuti_samples=len(SAMP)), open(I + "results/stageI2_private_split_windows.json", "w"))
print("FINISHED kg %.3f GB rchar %.3f GB" % (L.used() / 1e9, (rchar() - r0) / 1e9), flush=True)
