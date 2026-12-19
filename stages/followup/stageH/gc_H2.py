# Stage H2 track: GC and CpG per 1-kb bin from the UCSC REST API (hg19 sequence), only stage E pieces. ~1 request/s.
import numpy as np, urllib.request, gzip, json, time, sys
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); import fetch_H as FH
Hd = "/workspace/ghost-dna/followup/stageH/"; B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz")
n = len(B["piece"]); GC = np.full(n, np.nan); CPG = np.full(n, np.nan); NFR = np.full(n, np.nan); tot = 0
idx = {}
for i, (p, s) in enumerate(zip(B["piece"], B["bin_start"])): idx[(int(p), int(s))] = i
for k, (p, (c, s, e)) in enumerate(sorted(FH.PCS.items())):
    url = "https://api.genome.ucsc.edu/getData/sequence?genome=hg19;chrom=chr%s;start=%d;end=%d" % (c, s, e)
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers={"Accept-Encoding": "gzip"}); raw = urllib.request.urlopen(req, timeout=120).read(); break
        except Exception as ex:
            print("retry", p, ex, flush=True); time.sleep(10)
    else: print("FAILED piece", p, flush=True); continue
    tot += len(raw); seq = json.loads(gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw)["dna"].upper()
    for b0 in range(s, e, 1000):
        i = idx.get((p, b0))
        if i is None: continue
        w = seq[b0 - s:b0 - s + 1000]; acgt = sum(w.count(x) for x in "ACGT")
        if acgt < 500: continue
        GC[i] = (w.count("G") + w.count("C")) / acgt; CPG[i] = w.count("CG") / acgt; NFR[i] = 1 - acgt / len(w)
    if k % 50 == 0: print(k, "pieces", "MB %.1f" % (tot / 1e6), flush=True)
    time.sleep(1.0)
np.savez_compressed(Hd + "results/stageH2_gc_cpg_bins.npz", GC=GC, CPG=CPG, NFR=NFR)
open(Hd + "bytes_H.log", "a").write("UCSC_API_sequence_gzip\t%d\n" % tot); print("FINISHED MB %.1f" % (tot / 1e6), flush=True)
