import sys, os, gzip, json
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
Z5 = "/workspace/ghost-dna/followup/stageZ5/"
L.LOG = Z5 + "bytes_Z5.log"
L.LIMIT = 5_000_000_000

SITES_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
tbi_fn = Z5 + "scratch/1kg_sites.tbi"
tbi = L.parse_tbi(open(tbi_fn, "rb").read())

targets = json.load(open("/workspace/ghost-dna/followup/stageZ4/results/targets.json"))
print(f"{'name':<14} {'kind':<13} {'kb':>5} {'n_snv':>6} {'afr10_ooa0':>10} {'afr08_ooa0':>10} {'afr08_ooa02':>11} {'afr08_ooa05':>11} {'afr_gt_ooa10':>12}", flush=True)
for t in targets:
    ch = t["ch"]; s = t["s19"]; e = t["e19"]
    lin = tbi[ch][1]
    v0 = lin[min(s >> 14, len(lin)-1)]
    ei = min((e >> 14) + 1, len(lin)-1)
    a = v0 >> 16
    est = next(((x >> 16) for x in lin[ei:] if (x >> 16) > a), a + 200000)
    buf = L.http(SITES_URL, a, est + 70000, tag=f"probe2_{t['name']}")
    texts = []
    first = True
    for i, bs, dd in L.bgzf_iter2(buf):
        if len(dd) == 0: break
        if first: dd = dd[v0 & 0xffff:]; first = False
        texts.append(dd)
    data = b"".join(texts).decode("utf-8", "ignore")
    n_snv = c1 = c2 = c3 = c4 = c5 = 0
    for line in data.split("\n"):
        if not line or line[0] == "#": continue
        f = line.split("\t", 8)
        if len(f) < 8: continue
        pos = int(f[1])
        if pos < s: continue
        if pos > e: break
        if len(f[3]) != 1 or len(f[4]) != 1: continue
        n_snv += 1
        info = f[7]
        afr = eur = eas = sas = None
        for kv in info.split(";"):
            if kv.startswith("AFR_AF="): afr = float(kv[7:])
            elif kv.startswith("EUR_AF="): eur = float(kv[7:])
            elif kv.startswith("EAS_AF="): eas = float(kv[7:])
            elif kv.startswith("SAS_AF="): sas = float(kv[7:])
        if afr is None or eur is None or eas is None or sas is None: continue
        for af_a, af_e, af_ea, af_sa in ((afr, eur, eas, sas), (1-afr, 1-eur, 1-eas, 1-sas)):
            ooa_max = max(af_e, af_ea, af_sa)
            ooa_mean = (af_e + af_ea + af_sa) / 3.0
            if af_a >= 0.10 and ooa_max == 0.0: c1 += 1
            if af_a >= 0.08 and ooa_max == 0.0: c2 += 1
            if af_a >= 0.08 and ooa_mean <= 0.02: c3 += 1
            if af_a >= 0.08 and ooa_mean <= 0.05: c4 += 1
            if af_a - ooa_mean >= 0.10 and ooa_mean <= 0.10: c5 += 1
    print(f"{t['name']:<14} {t['kind']:<13} {(e-s)/1000:5.1f} {n_snv:6d} {c1:10d} {c2:10d} {c3:11d} {c4:11d} {c5:12d}", flush=True)
print(f"Total bytes used so far: {L.used()/1e6:.2f} MB", flush=True)
