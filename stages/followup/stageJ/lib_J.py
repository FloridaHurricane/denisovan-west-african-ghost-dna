# Stage J hmmix helpers (UNTESTED-HYPOTHESIS WORK): identical input building and decoding for real data and msprime simulations.
# hmmix 0.9.2 (Skov et al. 2018, PLoS Genet 14:e1007641; github.com/LauritsSkov/Introgression-detection), haploid (phased) mode, default initial parameters.
import os, json, subprocess, numpy as np
from multiprocessing import Pool
PMIN = 0.9
def write_inputs(od, data, nind):
    """data: {chrom_name: dict(pos, T (sites x 2*nind, 0/1 derived), out (bool, derived seen in outgroup), anc, der, callable (bool per 1-kb bin))}"""
    os.makedirs(od, exist_ok=True)
    with open(od + "/weights.bed", "w") as wf:
        for c, d in data.items():
            cb = d["callable"]; i = 0; n = len(cb)
            while i < n:
                if cb[i]:
                    j = i
                    while j + 1 < n and cb[j + 1]: j += 1
                    wf.write("%s\t%d\t%d\n" % (c, i * 1000, (j + 1) * 1000)); i = j + 1
                else: i += 1
    rates = {}
    for c, d in data.items():
        nb = (len(d["callable"]) + 999) // 1000; cnt = np.bincount(d["pos"][d["out"]] // 1000000, minlength=nb)[:nb]
        ck = np.add.reduceat(d["callable"].astype(float), np.arange(0, len(d["callable"]), 1000))[:nb]; rates[c] = (cnt, ck)
    tot = sum(r[0].sum() for r in rates.values()) / sum(r[1].sum() for r in rates.values())
    with open(od + "/mutrates.bed", "w") as mf:
        for c, (cnt, ck) in rates.items():
            for k in range(len(cnt)):
                if ck[k] > 50: mf.write("%s\t%d\t%d\t%.4f\n" % (c, k * 1000000, (k + 1) * 1000000, (cnt[k] / ck[k]) / tot))
    for i in range(nind):
        with open(od + "/obs_%02d.txt" % i, "w") as of:
            of.write("chrom\tpos\tancestral_base\tgenotype\n")
            for c, d in data.items():
                h1 = d["T"][:, 2 * i]; h2 = d["T"][:, 2 * i + 1]; sel = np.nonzero((h1 | h2).astype(bool) & ~d["out"])[0]
                for j in sel:
                    a, b = d["anc"][j], d["der"][j]; of.write("%s\t%d\t%s\t%s%s\n" % (c, d["pos"][j], a, b if h1[j] else a, b if h2[j] else a))
def _run(arg):
    od, i, hm = arg; o = od + "/obs_%02d.txt" % i; base = ["-obs=" + o, "-weights=" + od + "/weights.bed", "-mutrates=" + od + "/mutrates.bed", "-haploid"]
    p1 = subprocess.run([hm, "train"] + base + ["-out=" + od + "/trained_%02d.json" % i], capture_output=True, text=True)
    if p1.returncode: return i, "train ERR " + p1.stderr[-300:]
    p2 = subprocess.run([hm, "decode"] + base + ["-param=" + od + "/trained_%02d.json" % i, "-out=" + od + "/dec_%02d" % i], capture_output=True, text=True)
    return i, "ok" if p2.returncode == 0 else "decode ERR " + p2.stderr[-300:]
def run_hmmix(od, nind, nproc=4, hm=None):
    hm = hm or os.path.join(os.path.dirname(os.sys.executable), "hmmix")
    with Pool(nproc) as pool: st = pool.map(_run, [(od, i, hm) for i in range(nind)])
    return st
def segments(od, nind):
    """archaic segments per haplotype: list of (hapindex, chrom, start, end, mean_prob) with state Archaic and mean_prob >= PMIN; plus trained params"""
    seg = []; par = []
    for i in range(nind):
        for h in (1, 2):
            f = od + "/dec_%02d.hap%d.txt" % (i, h)
            if not os.path.exists(f): continue
            for l in open(f):
                t = l.rstrip("\n").split("\t")
                if t[0] == "chrom" or len(t) < 6: continue
                if t[4] == "Archaic" and float(t[5]) >= PMIN: seg.append((2 * i + h - 1, t[0], int(t[1]), int(t[2]), float(t[5])))
        tf = od + "/trained_%02d.json" % i
        if os.path.exists(tf): par.append(json.load(open(tf)))
    return seg, par
