#!/usr/bin/env python3
"""Fetch gnomAD HGDP+1KG phased haplotype slices (GRCh38) for the 34 Denisovan-looking stretches. UNTESTED HYPOTHESIS WORK."""
import sys, csv, os, json, numpy as np, pysam
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY")
import ylib as Y
A = "/workspace/ghost-dna/catalog/ape_check/"; Y.L.LOG = A + "bytes_ape_check.log"; Y.L.LIMIT = 48e6
rows = [r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
samples_saved = False
for r in rows:
    nm, ch, b, e = r["id"], r["ch"], int(r["b38"]), int(r["e38"])
    out = A + "haps/%s.npz" % nm
    if os.path.exists(out): continue
    if Y.L.used() > 46e6: print("BUDGET"); break
    u0 = Y.L.used()
    try:
        h, rid = Y.hdr(ch); ix = Y.csi(ch)
    except Exception as ex:
        print(nm, "skip header", repr(ex)[:100], flush=True); continue
    tmp = A + "scratch/tmp_%s.bcf" % nm
    Y.BR.fetch(Y.GN % ch, ix, rid, b, e, h, tmp, "gnomad_" + nm)
    vf = pysam.VariantFile(tmp); samples = list(vf.header.samples); ns = len(samples)
    pos = []; ref = []; alt = []; H = []
    for rec in vf:
        if rec.pos < b or rec.pos > e or len(rec.ref) != 1 or rec.alts is None or len(rec.alts) != 1 or len(rec.alts[0]) != 1: continue
        hh = np.array([s["GT"] for s in rec.samples.values()], dtype=np.int16)
        if hh.shape != (ns, 2) or hh.min() < 0 or hh.max() > 1: continue
        pos.append(rec.pos); ref.append(rec.ref); alt.append(rec.alts[0]); H.append(np.packbits(hh.reshape(-1).astype(np.uint8)))
    vf.close(); os.remove(tmp)
    if not samples_saved:
        json.dump(samples, open(A + "haps/samples.json", "w")); samples_saved = True
    np.savez_compressed(out, pos=np.array(pos, np.int64), ref=np.array(ref), alt=np.array(alt), H=np.array(H, np.uint8), nhap=2 * ns, b38=b, e38=e, ch=ch)
    print(nm, len(pos), "sites, bytes %.2f MB, total %.2f MB" % ((Y.L.used() - u0) / 1e6, Y.L.used() / 1e6), flush=True)
