import re
src = open("/workspace/ghost-dna/followup/stageL2/fetch_L2.py").read()
head = src.split('if __name__ == "__main__":')[0]
head = head.replace('LD = "/workspace/ghost-dna/followup/stageL2/"; SC = LD + "scratch/"; L.LOG = LD + "bytes_L.log"; L.LIMIT = float(os.environ.get("L2_LIMIT", 1.0e9))',
                    'LD = "/workspace/ghost-dna/followup/stageN/"; SC = LD + "scratch/"; L.LOG = LD + "bytes_N_san.log"; L.LIMIT = float(os.environ.get("N_LIMIT", 0.95e9))')
head = head.replace('CSI = "/workspace/ghost-dna/followup/stageH/hgdp1kgp_chr%s.filtered.SNV_INDEL.phased.shapeit5.bcf.csi"', 'CSI = "/workspace/ghost-dna/followup/stageN/scratch/idx/hgdp1kgp_chr%s.csi"')
head = head.replace('sys.path.insert(0, "/workspace/ghost-dna/followup/stageI"); import fetch_I as FI', 'sys.path.insert(0, "/workspace/ghost-dna/followup/stageI")')
assert "stageN/scratch/idx/hgdp" in head and "bytes_N_san" in head
head = head.replace("def csi(ch):\n", "def csi(ch):\n    if not os.path.exists(CSI % ch):\n        tmp = CSI % ch + '.%d' % os.getpid(); open(tmp, 'wb').write(L.http(URL % ch + '.csi', tag='gnomad_csi' + ch)); os.replace(tmp, CSI % ch)\n")
tail = r'''
ALT = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Altai/chr%s_mq25_mapab100.vcf.gz"
DEN = "https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr%s_mq25_mapab100.vcf.gz"
VIN = L.VIN
URLS = {"alt": ALT, "vin": VIN, "den": DEN}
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
        tags = ["alt", "vin", "den"] if x["set"] == "private" else ["alt"]; R = {"pos": pos}; msg = []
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
'''
open("/workspace/ghost-dna/followup/stageN/fetch_N_san.py", "w").write(head + tail)
