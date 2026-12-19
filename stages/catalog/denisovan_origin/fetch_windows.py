#!/usr/bin/env python3
"""GD-62: stream gnomAD HGDP+1KG phased haplotypes (hg38) and Altai Denisovan all-sites genotypes (hg19, MPI-EVA)
for +/-300 kb around each of the 34 Denisovan-looking stretches. Single-threaded. UNTESTED HYPOTHESIS WORK."""
import sys, os, csv, json, numpy as np, pysam
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY")
import ylib as Y
O = "/workspace/ghost-dna/catalog/denisovan_origin/"; Y.L.LOG = O + "bytes_denisovan_origin.log"; Y.L.LIMIT = 640e6
F = 300000
os.makedirs(O + "windows", exist_ok=True); os.makedirs(O + "scratch", exist_ok=True)
rows = [r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
B2 = {"A": 65, "C": 67, "G": 71, "T": 84}
for r in rows:
    nm, ch, b, e = r["id"], r["ch"], int(r["b38"]), int(r["e38"])
    out = O + "windows/%s.npz" % nm
    if os.path.exists(out): continue
    if Y.L.used() > 680e6: print("BUDGET"); break
    u0 = Y.L.used(); b0, e0 = max(1, b - F), e + F
    h, rid = Y.hdr(ch); ix = Y.csi(ch); tmp = O + "scratch/tmp_%s.bcf" % nm
    Y.BR.fetch(Y.GN % ch, ix, rid, b0, e0, h, tmp, "gnomad_flank_" + nm)
    vf = pysam.VariantFile(tmp); samples = list(vf.header.samples); ns = len(samples)
    pos = []; ref = []; alt = []; H = []
    for rec in vf:
        if rec.pos < b0 or rec.pos > e0 or len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        hh = np.array([s["GT"] for s in rec.samples.values()], dtype=np.int16)
        if hh.shape != (ns, 2) or hh.min() < 0 or hh.max() > 1: continue
        pos.append(rec.pos); ref.append(rec.ref); alt.append(rec.alts[0]); H.append(np.packbits(hh.reshape(-1).astype(np.uint8)))
    vf.close(); os.remove(tmp)
    pos = np.array(pos, np.int64)
    # hg38 -> hg19 mapping per site
    s19, e19, bb = Y.hg19_span(ch, b0, e0); bb = bb[np.argsort(bb[:, 1])]
    p19 = np.full(len(pos), -1, np.int64)
    for i, p in enumerate(pos):
        q0 = p - 1; j = np.searchsorted(bb[:, 1], q0, "right") - 1
        if j >= 0 and q0 < bb[j, 1] + bb[j, 2]: p19[i] = bb[j, 0] + q0 - bb[j, 1] + 1
    where = {int(p): i for i, p in enumerate(p19) if p > 0}
    den_n = np.full(len(pos), -1, np.int8); den_gq = np.full(len(pos), -1, np.float32); den_dp = np.full(len(pos), -1, np.int16)
    cov = []; dpos = []; dref = []; dgt = []; dgq = []
    for p, f in Y.stream(Y.ARCH["den"], Y.tbi("den", ch), ch, s19 - 1, e19 + 1, "den_flank_" + nm):
        d = dict(zip(f[8].split(b":"), f[9].split(b":")))
        gt = d.get(b"GT", b".").decode()
        if "." in gt: continue
        refb = f[3].decode()
        if len(refb) != 1 or refb not in B2: continue
        als = [refb] + [x for x in f[4].decode().split(",") if x != "."]
        try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
        except Exception: continue
        if len(gg) != 2 or any(len(x) != 1 or x not in B2 for x in gg): continue
        try: q = float(d.get(b"GQ", b"-1"))
        except Exception: q = -1
        cov.append(p); dpos.append(p); dref.append(B2[refb]); dgt.append((B2[gg[0]], B2[gg[1]])); dgq.append(q)
        i = where.get(p)
        if i is None: continue
        if any(x not in (ref[i], alt[i]) for x in gg): continue
        den_n[i] = sum(x == alt[i] for x in gg); den_gq[i] = q
        try: den_dp[i] = int(d.get(b"DP", b"-1"))
        except Exception: pass
    cov = np.array(cov, np.int64)
    # callable runs (hg19) for denominators
    runs = []
    if len(cov):
        s = cov[0]; prev = cov[0]
        for p in cov[1:]:
            if p != prev + 1: runs.append((s, prev)); s = p
            prev = p
        runs.append((s, prev))
    np.savez_compressed(out, pos=pos, pos19=p19, ref=np.array(ref), alt=np.array(alt), H=np.array(H, np.uint8), nhap=2 * ns,
        den_n=den_n, den_gq=den_gq, den_dp=den_dp, runs19=np.array(runs, np.int64).reshape(-1, 2),
        den_pos19=np.array(dpos, np.int64), den_ref=np.array(dref, np.uint8), den_gt=np.array(dgt, np.uint8).reshape(-1, 2), den_gq_all=np.array(dgq, np.float32),
        blocks19=bb, b38=b, e38=e, b0=b0, e0=e0, s19=s19, e19=e19, ch=ch)
    json.dump(samples, open(O + "windows/samples.json", "w"))
    print(nm, len(pos), "sites; den called", int((den_n >= 0).sum()), "; den callable", len(cov), "; bytes %.2f MB, total %.2f MB" % ((Y.L.used() - u0) / 1e6, Y.L.used() / 1e6), flush=True)
