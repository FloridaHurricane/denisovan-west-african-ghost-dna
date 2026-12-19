# Stage Z4: fetch Ensembl REST EPO 4-ape alignment (GRCh38) for the 11 loci.
import os, sys, json, time, urllib.request, urllib.error, numpy as np

Z4 = "/workspace/ghost-dna/followup/stageZ4/"
LOG = Z4 + "bytes_Z4.log"
CAP = 24_000_000

def used():
    if not os.path.exists(LOG): return 0
    return sum(int(l.split()[0]) for l in open(LOG) if l.strip())

def log_bytes(n, tag):
    with open(LOG, "a") as f: f.write(f"{n}\t{tag}\tensembl\n")

def fetch_epo_raw(ch, b, e, tag):
    if used() > CAP: raise RuntimeError("Cap exceeded")
    url = (f"https://rest.ensembl.org/alignment/region/human/{ch}:{b}-{e}"
           "?method=EPO;species_set_group=primates"
           ";display_species_set=homo_sapiens"
           ";display_species_set=pan_troglodytes"
           ";display_species_set=gorilla_gorilla"
           ";display_species_set=pongo_abelii")
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "GhostDNA-research/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        raw = resp.read()
    log_bytes(len(raw), tag)
    return json.loads(raw)

def fetch_epo_adaptive(ch, b, e, nm):
    try:
        return fetch_epo_raw(ch, b, e, f"epo_{nm}_{b}")
    except urllib.error.HTTPError as err:
        if err.code == 500 and (e - b) > 5000:
            # subdivide into 5 kb chunks
            out = []
            cur = b
            while cur <= e:
                ce = min(e, cur + 4999)
                try:
                    out.extend(fetch_epo_raw(ch, cur, ce, f"epo_{nm}_{cur}"))
                except urllib.error.HTTPError as err2:
                    print(f"  WARN: {nm} {cur}-{ce} HTTP {err2.code}, skipping subchunk", flush=True)
                cur = ce + 1
                time.sleep(0.2)
            return out
        raise

def parse_epo(blocks, b, e):
    L = e - b + 1
    h_arr = np.zeros(L, dtype=np.uint8)
    c_arr = np.zeros(L, dtype=np.uint8)
    g_arr = np.zeros(L, dtype=np.uint8)
    o_arr = np.zeros(L, dtype=np.uint8)
    valid = {ord(x) for x in "ACGT"}
    for blk in blocks:
        alns = {a["species"]: a for a in blk.get("alignments", [])}
        if "homo_sapiens" not in alns: continue
        hs = alns["homo_sapiens"]
        hseq = hs["seq"].upper()
        cseq = alns.get("pan_troglodytes", {}).get("seq", "").upper()
        gseq = alns.get("gorilla_gorilla", {}).get("seq", "").upper()
        oseq = alns.get("pongo_abelii", {}).get("seq", "").upper()
        pos = hs["start"]
        if hs.get("strand", 1) != 1: continue
        for i, hb in enumerate(hseq):
            if hb == "-": continue
            if b <= pos <= e:
                idx = pos - b
                ob = ord(hb)
                if ob in valid: h_arr[idx] = ob
                if i < len(cseq) and ord(cseq[i]) in valid: c_arr[idx] = ord(cseq[i])
                if i < len(gseq) and ord(gseq[i]) in valid: g_arr[idx] = ord(gseq[i])
                if i < len(oseq) and ord(oseq[i]) in valid: o_arr[idx] = ord(oseq[i])
            pos += 1
    anc = np.zeros(L, dtype=np.uint8)
    conf = np.zeros(L, dtype=np.uint8)
    for i in range(L):
        c, g, o = int(c_arr[i]), int(g_arr[i]), int(o_arr[i])
        if c and c == g and c == o: anc[i] = c; conf[i] = 3
        elif c and (c == g or c == o): anc[i] = c; conf[i] = 2
        elif g and g == o: anc[i] = g; conf[i] = 2
        elif c and g == 0 and o == 0: anc[i] = c; conf[i] = 1
    return h_arr, c_arr, g_arr, o_arr, anc, conf

targets = json.load(open(Z4 + "results/targets.json"))
for t in targets:
    nm = t["name"]; ch = t["ch"]; b = t["b38"]; e = t["e38"]
    out = Z4 + f"ancestral/{nm}.npz"
    if os.path.exists(out):
        print(nm, "exists"); continue
    all_blocks = []
    cur = b
    while cur <= e:
        ce = min(e, cur + 19999)
        blks = fetch_epo_adaptive(ch, cur, ce, nm)
        all_blocks.extend(blks)
        cur = ce + 1
        time.sleep(0.25)
    h, c, g, o, anc, conf = parse_epo(all_blocks, b, e)
    np.savez_compressed(out, b38=b, e38=e, h=h, c=c, g=g, o=o, anc=anc, conf=conf)
    cov2 = (conf >= 2).mean() * 100
    cov3 = (conf == 3).mean() * 100
    print(f"{nm:14s} L={e-b+1:5d}bp  anc(>=2apes)={cov2:5.1f}%  all3={cov3:5.1f}%  used={used()/1e6:.2f} MB", flush=True)
