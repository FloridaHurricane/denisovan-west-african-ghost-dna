#!/usr/bin/env python3
"""Ape check: fetch Ensembl EPO primate slices (human, chimp, bonobo, gorilla, orangutan) for the 34
Denisovan-looking catalog stretches + the Stage Z4 block D tract. Same parsing as followup2/mut_local_divergence.py.
UNTESTED HYPOTHESIS WORK."""
import csv, json, time, os, urllib.request, gzip, sys
import numpy as np
A = "/workspace/ghost-dna/catalog/ape_check/"; LOG = A + "bytes_ape_check.log"; LIMIT = 48e6
SP = {"H": "homo_sapiens", "C": "pan_troglodytes", "B": "pan_paniscus", "G": "gorilla_gorilla", "O": "pongo_abelii"}
def used():
    return sum(int(l.split("\t")[0]) for l in open(LOG) if l.strip()) if os.path.exists(LOG) else 0
def get(url, tag):
    if used() > LIMIT: raise RuntimeError("budget")
    err = None
    for a in range(3):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json", "Accept-Encoding": "gzip", "User-Agent": "ghost-dna-research"})
            with urllib.request.urlopen(req, timeout=90) as r: raw = r.read()
            open(LOG, "a").write("%d\t%s\tstream\n" % (len(raw), tag))
            if raw[:2] == b"\x1f\x8b": raw = gzip.decompress(raw)
            return json.loads(raw)
        except Exception as e:
            err = e; time.sleep(3 * (a + 1))
    print("FAIL", tag, err, flush=True); return None
def epo(ch, b38, e38, tag):
    n = e38 - b38 + 1
    arr = {s: np.zeros(n, np.uint8) for s in SP}
    cur = b38
    while cur <= e38:
        ce = min(e38, cur + 19999)
        url = f"https://rest.ensembl.org/alignment/region/human/{ch}:{cur}-{ce}?method=EPO;species_set_group=primates" + "".join(";display_species_set=" + v for v in SP.values())
        blks = get(url, tag)
        if isinstance(blks, list):
            for blk in blks:
                alns = {a["species"]: a for a in blk.get("alignments", [])}
                hs = alns.get("homo_sapiens")
                if not hs or hs.get("strand", 1) != 1: continue
                seqs = {s: alns.get(v, {}).get("seq", "").upper() for s, v in SP.items()}
                p = hs["start"]
                for i, hb in enumerate(seqs["H"]):
                    if hb == "-": continue
                    if b38 <= p <= e38:
                        for s in SP:
                            sq = seqs[s]
                            if i < len(sq): arr[s][p - b38] = ord(sq[i]) if sq[i] in "ACGT" else 0
                    p += 1
        cur = ce + 1; time.sleep(0.15)
    return arr
rows = [r for r in csv.DictReader(open("/workspace/ghost-dna/trace-zenodo/catalog203.tsv"), delimiter="\t") if r["cat"] == "Denisovan-looking"]
todo = [("blockD_Z4", "10", 64664651, 64698911)] + [(r["id"], r["ch"], int(r["b38"]), int(r["e38"])) for r in rows]
os.makedirs(A + "epo", exist_ok=True)
for nm, ch, b, e in todo:
    out = A + "epo/%s.npz" % nm
    if os.path.exists(out): continue
    a = epo(ch, b, e, "epo_" + nm)
    np.savez_compressed(out, ch=ch, b38=b, e38=e, **a)
    print(nm, "H called", int((a["H"] > 0).sum()), "bytes %.2f MB" % (used() / 1e6), flush=True)
print("done bytes %.2f MB" % (used() / 1e6))
