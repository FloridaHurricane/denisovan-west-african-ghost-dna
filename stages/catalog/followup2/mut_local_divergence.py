#!/usr/bin/env python3
"""Follow-up 2, part 2: local ape divergence around chr10 block D from Ensembl EPO primate alignments.
Measures human-chimp, human-gorilla, chimp-gorilla (and human-orangutan) divergence in block D, its +-100 kb
and +-1 Mb flanks, and in a sample of the Stage Z9 genome-wide baseline windows. UNTESTED HYPOTHESIS WORK."""
import sys, json, time, os, urllib.request, gzip
import numpy as np
F2 = "/workspace/ghost-dna/catalog/followup2/"; LOG = F2 + "bytes_followup2.log"
LIMIT = 1.9e9
CODE = {"A": 1, "C": 2, "G": 3, "T": 4}
def used():
    if not os.path.exists(LOG): return 0
    return sum(int(l.split("\t")[0]) for l in open(LOG) if l.strip())
def get(url, tag):
    if used() > LIMIT: raise RuntimeError("budget")
    for a in range(3):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json", "Accept-Encoding": "gzip", "User-Agent": "ghost-dna-research"})
            with urllib.request.urlopen(req, timeout=90) as r:
                raw = r.read()
            open(LOG, "a").write("%d\t%s\tstream\n" % (len(raw), tag))
            if raw[:2] == b"\x1f\x8b": raw = gzip.decompress(raw)
            return json.loads(raw)
        except Exception as e:
            err = e; time.sleep(3 * (a + 1))
    print("FAIL", tag, err, flush=True); return None

def epo_hg38(ch, b38, e38, tag):
    """returns dict species -> uint8 array over hg38 positions b38..e38 (human ungapped positions kept by hg38 coord)."""
    n = e38 - b38 + 1
    arr = {s: np.zeros(n, np.uint8) for s in ("H", "C", "G", "O")}
    cur = b38
    while cur <= e38:
        ce = min(e38, cur + 19999)
        url = (f"https://rest.ensembl.org/alignment/region/human/{ch}:{cur}-{ce}?method=EPO;species_set_group=primates"
               ";display_species_set=homo_sapiens;display_species_set=pan_troglodytes;display_species_set=gorilla_gorilla;display_species_set=pongo_abelii")
        blks = get(url, tag)
        if isinstance(blks, list):
            for blk in blks:
                alns = {a["species"]: a for a in blk.get("alignments", [])}
                hs = alns.get("homo_sapiens")
                if not hs or hs.get("strand", 1) != 1: continue
                seqs = {"H": hs["seq"].upper(), "C": alns.get("pan_troglodytes", {}).get("seq", "").upper(),
                        "G": alns.get("gorilla_gorilla", {}).get("seq", "").upper(), "O": alns.get("pongo_abelii", {}).get("seq", "").upper()}
                p = hs["start"]
                for i, hb in enumerate(seqs["H"]):
                    if hb == "-": continue
                    if b38 <= p <= e38:
                        for s in seqs:
                            sq = seqs[s]
                            if i < len(sq): arr[s][p - b38] = CODE.get(sq[i], 0)
                    p += 1
        cur = ce + 1
        time.sleep(0.1)
    return arr

def div(arr, m, x, y):
    ok = m & (arr[x] > 0) & (arr[y] > 0)
    n = int(ok.sum())
    return (float((arr[x][ok] != arr[y][ok]).sum()) / n if n else float("nan")), n

def stats(arr, m=None):
    if m is None: m = np.ones(len(arr["H"]), bool)
    out = {}
    for x, y in (("H", "C"), ("H", "G"), ("C", "G"), ("H", "O")):
        d, n = div(arr, m, x, y); out["d_%s%s" % (x, y)] = round(d, 5); out["n_%s%s" % (x, y)] = n
    out["human_callable_frac"] = round(float(((arr["H"] > 0) & m).sum() / max(1, m.sum())), 4)
    return out

if __name__ == "__main__":
    B0, B1 = 64664651, 64698911   # block D hg38 (Stage Z12 / catalog b38..e38)
    res = {"blockD_hg38": [B0, B1]}
    # +-1 Mb around block D, in one pass
    S, E = B0 - 1_000_000, B1 + 1_000_000
    arr = epo_hg38("10", S, E, "epo_chr10_blockD_pm1Mb")
    pos = np.arange(S, E + 1)
    inb = (pos >= B0) & (pos <= B1)
    f100 = ((pos >= B0 - 100_000) & (pos < B0)) | ((pos > B1) & (pos <= B1 + 100_000))
    f1m = ((pos >= S) & (pos < B0 - 100_000)) | ((pos > B1 + 100_000) & (pos <= E))
    res["blockD"] = stats(arr, inb)
    res["flanks_100kb"] = stats(arr, f100)
    res["flanks_1Mb_excl_100kb"] = stats(arr, f1m)
    res["flanks_1Mb_all"] = stats(arr, ~inb)
    # 34.3-kb sliding windows across the +-1 Mb region, step 10 kb
    wins = []
    for s in range(S, E - 34260 + 1, 10000):
        m = (pos >= s) & (pos < s + 34260)
        st = stats(arr, m); st["start"] = s; st["overlaps_blockD"] = bool(s < B1 and s + 34260 > B0)
        wins.append(st)
    res["local_windows_34kb"] = wins
    # baseline windows
    base = [json.loads(l) for l in open("/workspace/ghost-dna/followup/stageZ9/results/baseline_360.jsonl") if l.strip()]
    base = [r for r in base if r.get("status") == "ok" and r.get("d_hc", 0) > 0]
    nb = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    rng = np.random.default_rng(20261217)
    pick = [base[i] for i in sorted(rng.choice(len(base), min(nb, len(base)), replace=False))]
    bl = []
    for r in pick:
        a = epo_hg38(str(r["ch"]), int(r["b38"]), int(r["e38"]), "epo_base_" + r["name"])
        st = stats(a); st.update({"name": r["name"], "ch": r["ch"], "z9_d_hc": r["d_hc"]})
        bl.append(st)
        print(r["name"], st["d_HC"], st["d_HG"], st["d_CG"], "bytes %.1f MB" % (used() / 1e6), flush=True)
    res["baseline_windows"] = bl
    res["z9_baseline_all_d_hc"] = {"n": len(base), "mean": round(float(np.mean([r["d_hc"] for r in base])), 5),
                                   "median": round(float(np.median([r["d_hc"] for r in base])), 5)}
    json.dump(res, open(F2 + "results/mut_local_divergence.json", "w"), indent=1)
    print("done, bytes %.1f MB" % (used() / 1e6))
