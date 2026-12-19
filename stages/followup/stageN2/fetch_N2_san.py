# Stage L2 pass 1 (copy of stageL/fetch_L.py without the Vindija stream; archaic genotypes are fetched in pass 2 only for the deep windows). Original header: Stage L streaming (UNTESTED-HYPOTHESIS WORK): San + Mbuti (and Biaka, Mandenka, Yoruba-HGDP, 1KG YRI, 1KG EUR+EAS frequencies) from the open gnomAD HGDP+1KG
# phased v2 BCFs (Koenig et al. 2024; HGDP: Bergstrom et al. 2020, "freely available with no restrictions"), GRCh38, read by region with cyvcf2/htslib (local .csi
# copies from stage H, so no index is cached in the working directory). Regions are stage I hg19 regions (scan 1-Mb blocks, TRACE shared_all6 units),
# lifted hg19->hg38 with the UCSC chain (same-strand blocks). Ancestral allele = chimpanzee panTro4 base (UCSC hg19ToPanTro4 chain, UCSC REST sequence API).
# Vindija33.19 genotypes (Pruefer et al. 2017, hg19). CpG context from the hg19 sequence (UCSC REST). All bytes logged to stageL/bytes_L.log.
import sys, os, gzip, json, time, random, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageL2"); import bcfrange as BR
os.environ.setdefault("CURL_CA_BUNDLE", "/etc/ssl/certs/ca-certificates.crt")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
sys.path.insert(0, "/workspace/ghost-dna/followup/stageI")
LD = "/workspace/ghost-dna/followup/stageN2/"; SC = LD + "scratch/"; L.LOG = LD + "bytes_N2_san.log"; L.LIMIT = float(os.environ.get("N_LIMIT", 0.15e9))
URL = "https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf"
CSI = "/workspace/ghost-dna/followup/stageN2/scratch/idx/hgdp1kgp_chr%s.csi"
os.makedirs(SC + "reg", exist_ok=True); os.makedirs(SC + "idx", exist_ok=True)
def rchar():
    for l in open("/proc/self/io"):
        if l.startswith("rchar"): return int(l.split()[1])
def get(url, fn, tag):
    if not os.path.exists(fn): open(fn, "wb").write(L.http(url, tag=tag))
    return fn
def chain(fn, plus_only_same=False):
    B = {}
    with gzip.open(fn, "rt") as f:
        cur = None; cid = 0
        for line in f:
            t = line.split()
            if not t: continue
            if t[0] == "chain": cur = (t[2], t[7], t[9], t[4]); tp, qp = int(t[5]), int(t[10]); cid += 1; continue
            sz = int(t[0])
            if cur[2] == "+" and cur[3] == "+" and (not plus_only_same or cur[0] == cur[1]): B.setdefault(cur[0], []).append((tp, qp, sz, cid, cur[1]))
            if len(t) == 3: tp += sz + int(t[1]); qp += sz + int(t[2])
    return B
CH38 = CHPT = None; GRP = {}; IDX = {}
def init():
    global CH38, CHPT, GRP, IDX
    CH38 = {k: np.array([b[:4] for b in sorted(v)], np.int64) for k, v in chain(SC + "hg19ToHg38.over.chain.gz", True).items()}
    raw = chain(SC + "hg19ToPanTro4.over.chain.gz"); CHPT = {k: (np.array([b[:4] for b in sorted(v)], np.int64), [b[4] for b in sorted(v)]) for k, v in raw.items()}
    G = json.load(open(SC + "groups.json"))
    GRP = G
def seqapi(genome, ch, s0, s1):
    out = []
    for a in range(s0, s1, 500000):
        b = min(s1, a + 500000); time.sleep(1.0)
        txt = L.http("https://api.genome.ucsc.edu/getData/sequence?genome=%s;chrom=%s;start=%d;end=%d" % (genome, ch, a, b), tag="ucsc_%s_%s_%d" % (genome, ch, a)); out.append(json.loads(txt)["dna"])
    return "".join(out).upper()
def worker(a):
    ch, beg, end, cls = a; fn = SC + "reg/%s_%s_%d_%d.npz" % (cls, ch, beg, end)
    if os.path.exists(fn): return fn, "exists"
    import cyvcf2
    try:
        if L.used() > L.LIMIT: return fn, "BUDGET"
        S19 = None if cls == "W" else seqapi("hg19", "chr" + ch, beg - 1, end + 1)
        # hg19 -> hg38 spans
        b = CH38["chr" + ch]; m = (b[:, 0] < end) & (b[:, 0] + b[:, 2] > beg); bb = b[m]
        if len(bb) == 0: return fn, "nolift"
        spans = []
        for tp, qp, sz, cid in bb:
            qs = qp + max(0, beg - tp); qe = qp + min(sz, end - tp)          # clip each chain block to the hg19 region (bug fix 17 Dec: unclipped blocks over-fetched)
            if spans and qs - spans[-1][1] < 20000 and qs >= spans[-1][0]: spans[-1][1] = max(spans[-1][1], qe)
            else: spans.append([qs, qe])
        bq = bb[np.argsort(bb[:, 1])]
        hdr, rid = header(ch); idx = csi(ch); tmp = SC + "tmp_%d.bcf" % os.getpid(); recs = []; gi = None
        for s, e in spans:
            BR.fetch(URL % ch, idx, rid, s, e, hdr, tmp, "gnomad_%s_%d" % (ch, beg))
            v = cyvcf2.VCF(tmp, samples=GRP["all"], threads=1)
            if gi is None: col = {s_: i for i, s_ in enumerate(v.samples)}; gi = {k: np.array([col[s_] for s_ in GRP[k] if s_ in col]) for k in GRP if k != "all"}
            for x in v:
                if x.POS <= s or x.POS > e: continue
                if len(x.REF) != 1 or len(x.ALT) != 1 or len(x.ALT[0]) != 1: continue
                q0 = x.POS - 1; j = np.searchsorted(bq[:, 1], q0, "right") - 1
                if j < 0 or q0 >= bq[j, 1] + bq[j, 2]: continue
                p19 = int(bq[j, 0] + q0 - bq[j, 1]) + 1
                if p19 <= beg or p19 > end: continue
                if S19 is not None and S19[p19 - beg] not in (x.REF, x.ALT[0]): continue
                recs.append((p19, x.REF, x.ALT[0], x.genotype.array()[:, :2]))
            v.close(); os.remove(tmp)
        if not recs: return fn, "novar"
        recs.sort(key=lambda r: r[0])
        pos = np.array([r[0] for r in recs]); G = np.stack([r[3] for r in recs])          # sites x samples x 2 (ALT=1)
        if cls == "W":
            fr = {k: G[:, gi[k], :].reshape(len(pos), -1).mean(1).astype(np.float32) for k in gi}
            np.savez_compressed(fn, pos=pos, ch=ch, beg=beg, end=end, cls=cls, **{"f_" + k: v_ for k, v_ in fr.items()}); return fn, "ok W %d sites" % len(pos)
        # chimp
        anc = np.full(len(pos), -1, np.int8); cb, cq = CHPT.get("chr" + ch, (np.zeros((0, 4), np.int64), []))
        mm = np.where((cb[:, 0] < end) & (cb[:, 0] + cb[:, 2] > beg))[0]
        if len(mm):
            cids = cb[mm, 3]; top = np.bincount(cids - cids.min(), weights=cb[mm, 2]).argmax() + cids.min(); sel = mm[cids == top]; qc = cq[sel[0]]
            tb = cb[sel]; qs, qe = int(tb[:, 1].min()), int((tb[:, 1] + tb[:, 2]).max())
            if qe - qs < 2.5 * (end - beg) + 100000:
                CS = seqapi("panTro4", qc, qs, qe)
                j = np.searchsorted(tb[:, 0], pos - 1, "right") - 1; ok = (j >= 0) & (pos - 1 < tb[np.maximum(j, 0), 0] + tb[np.maximum(j, 0), 2])
                for k in np.where(ok)[0]:
                    c = CS[int(tb[j[k], 1] + (pos[k] - 1 - tb[j[k], 0])) - qs]
                    if c == recs[k][1]: anc[k] = 0
                    elif c == recs[k][2]: anc[k] = 1
        cpg = np.array([(S19[p - beg] == "C" and S19[p - beg + 1] == "G") or (S19[p - beg] == "G" and S19[p - beg - 1] == "C") or
                        (r[2] == "C" and S19[p - beg + 1] == "G") or (r[2] == "G" and S19[p - beg - 1] == "C") for p, r in zip(pos, recs)])
        fr = {k: G[:, gi[k], :].reshape(len(pos), -1).mean(1).astype(np.float32) for k in gi}
        T = G[:, gi["target"], :].reshape(len(pos), -1).astype(np.uint8)
        np.savez_compressed(fn, pos=pos, T=np.packbits(T, axis=1), nT=T.shape[1], anc=anc, ref=np.array([r[1] for r in recs]), alt=np.array([r[2] for r in recs]), cpg=cpg, ch=ch, beg=beg, end=end, cls=cls, **{"f_" + k: v_ for k, v_ in fr.items()})
        return fn, "ok %d sites, anc %d" % (len(pos), int((anc >= 0).sum()))
    except L.BudgetStop: return fn, "BUDGET"
    except Exception as e: return fn, "ERR %r" % (e,)
def header(ch):
    hf = SC + "idx/hdr%s.bin" % ch
    if not os.path.exists(hf):
        tmp = hf + ".%d" % os.getpid(); open(tmp, "wb").write(BR.header(URL % ch, "gnomad_hdr%s" % ch)); os.replace(tmp, hf)
    h = open(hf, "rb").read(); t = h[9:].split(b"\x00")[0].decode(); names = []
    for l in t.split("\n"):
        if l.startswith("##contig=<ID="): names.append(l[13:].split(",")[0].rstrip(">"))
    return h, names.index("chr" + ch)
def csi(ch):
    if not os.path.exists(CSI % ch):
        tmp = CSI % ch + '.%d' % os.getpid(); open(tmp, 'wb').write(L.http(URL % ch + '.csi', tag='gnomad_csi' + ch)); os.replace(tmp, CSI % ch)
    d = open(CSI % ch, "rb").read()
    if d[:2] == b"\x1f\x8b": d = gzip.decompress(d)
    return BR.parse_csi(d)
def get_idx(ch):
    t = SC + "idx/vin%s.tbi" % ch
    if not os.path.exists(t):
        tmp = t + ".%d" % os.getpid(); open(tmp, "wb").write(gzip.decompress(L.http(L.VIN % ch + ".tbi", tag="index_vin" + ch))); os.replace(tmp, t)
    return t

ALT = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz"
DEN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
VIN = L.VIN
CHAG = "https://cdna.eva.mpg.de/neandertal/Chagyrskaya/VCF/chr%s.noRB.vcf.gz"
URLS = {"chag": CHAG, "den": DEN}
def aidx(tag, ch):
    t = SC + "idx/%s%s.tbi" % (tag, ch)
    if not os.path.exists(t):
        tmp = t + ".%d" % os.getpid(); open(tmp, "wb").write(gzip.decompress(L.http(URLS[tag] % ch + ".tbi", tag="index_%s%s" % (tag, ch)))); os.replace(tmp, t)
    return L.parse_tbi(open(t, "rb").read())
def arch_counts(tag, ch, beg, end, pos, ref, alt):
    n = len(pos); cr = np.full(n, -1, np.int8); ca = np.full(n, -1, np.int8); gq = np.full(n, -1, np.float32); dp = np.full(n, -1, np.int16); pi = {int(p): k for k, p in enumerate(pos)}; ncall = 0
    v0, lin = L.start_voff(aidx(tag, ch), ch, beg, end)
    if v0 is None: return cr, ca, gq, dp, 0
    for l in L.fetch_until(URLS[tag] % ch, v0, lin, end, "%s_%s_%d" % (tag, ch, beg)).split(b"\n"):
        f = l.split(b"\t", 9)
        if len(f) < 10: continue
        try: p = int(f[1])
        except: continue
        if p <= beg: continue
        if p > end: break
        d = dict(zip(f[8].split(b":"), f[9].split(b":"))); gt = d.get(b"GT", b".").decode()
        if "." in gt: continue
        ncall += 1; k = pi.get(p)
        if k is None: continue
        als = [f[3].decode()] + [y for y in f[4].decode().split(",") if y != "."]
        try: gg = [als[int(y)] for y in gt.replace("|", "/").split("/")]
        except: continue
        cr[k] = sum(g == str(ref[k]) for g in gg); ca[k] = sum(g == str(alt[k]) for g in gg)
        try: gq[k] = float(d.get(b"GQ", b"-1")); dp[k] = int(d.get(b"DP", b"-1"))
        except: pass
    return cr, ca, gq, dp, ncall
def job(x):
    ch, s0 = x["ch"], x["s0"]; beg, end = s0 - 1, s0 + 10000; out = SC + "arc/%s_%d.npz" % (ch, s0)
    if os.path.exists(out): return out, "exists"
    try:
        if L.used() > L.LIMIT: return out, "BUDGET"
        rf, st = worker((ch, beg, end, "X"))
        if not (st.startswith("ok") or st == "exists"): return out, "REG " + st
        z = np.load(rf); ok = (z["anc"] >= 0) & ~z["cpg"]; pos, ref, alt = z["pos"][ok], z["ref"][ok], z["alt"][ok]
        m = (pos >= s0) & (pos < s0 + 10000); pos, ref, alt = pos[m], ref[m], alt[m]
        tags = ["chag", "den"]; R = {"pos": pos}; msg = []
        for tg in tags:
            cr, ca, gq, dp, nc = arch_counts(tg, ch, beg, end, pos, ref, alt)
            R[tg + "_r"] = cr; R[tg + "_a"] = ca; R[tg + "_gq"] = gq; R[tg + "_dp"] = dp; R[tg + "_ncalled"] = nc; msg.append("%s %d/%d" % (tg, int((ca >= 0).sum()), len(pos)))
        os.makedirs(SC + "arc", exist_ok=True); np.savez_compressed(out, **R); return out, "ok " + " ".join(msg)
    except L.BudgetStop: return out, "BUDGET"
    except Exception as e: return out, "ERR %r" % (e,)
if __name__ == "__main__":
    from multiprocessing import Pool
    get("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz", SC + "hg19ToHg38.over.chain.gz", "chain38")
    get("https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToPanTro4.over.chain.gz", SC + "hg19ToPanTro4.over.chain.gz", "chainPT4")
    meta = get("https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/metadata/hgdp_wgs.20190516.metadata.txt", SC + "hgdp_meta.txt", "hgdp_meta")
    if not os.path.exists(SC + "groups.json"):
        h21 = header("21")[0]; txt = h21[9:].split(b"\x00")[0].decode(); vs = [l for l in txt.split("\n") if l.startswith("#CHROM")][0].split("\t")[9:]; S = set(vs); pop = {}
        for l in list(open(meta))[1:]:
            t = l.rstrip("\n").split("\t"); ids = [t[0]] + ([t[1].split(".", 1)[1]] if "." in t[1] else [])
            for i in ids:
                if i in S: pop[i] = t[5]
        get("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel", SC + "panel.txt", "panel")
        pan = [l.rstrip("\n").split("\t") for l in open(SC + "panel.txt")][1:]
        g = {k: sorted(s for s, p in pop.items() if p == k) for k in ("San", "Mbuti", "Biaka", "Mandenka", "Yoruba")}
        g["YRI"] = [p[0] for p in pan if p[1] == "YRI" and p[0] in S]; g["nonAfr"] = [p[0] for p in pan if p[2] in ("EUR", "EAS") and p[0] in S]
        g["target"] = g["San"] + g["Mbuti"]; g["all"] = sorted(set(sum((g[k] for k in g), [])))
        json.dump(g, open(SC + "groups.json", "w")); print({k: len(v) for k, v in g.items()}, flush=True)
    J = json.load(open(SC + "jobs.json"))["san"]; lim = int(os.environ.get("NJOBS", len(J))); J = J[:lim]; print(len(J), "windows", flush=True)
    n = 0; bad = 0
    with Pool(int(os.environ.get("NPROC", 2)), initializer=init) as pool:
        for fn, st in pool.imap(job, J):
            n += 1; print(n, len(J), os.path.basename(fn), st, "used %.3f GB" % (L.used() / 1e9), flush=True)
            if st.startswith("BUDGET"): pool.terminate(); break
            if st.startswith("ERR"):
                bad += 1
                if bad >= 2: print("STOP: second error"); pool.terminate(); break
    print("FINISHED", flush=True)
