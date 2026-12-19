import sys, json
sys.path.insert(0, "/workspace/ghost-dna/followup/stageT")
from lib_T import *
z = load("chr10_main"); pos = z["pos"]; HA = unpack(z).astype(np.int8); o = []
for s in [s for s in P["regions"]["chr10_main"]["segs"] if s["label"] == "DEN" and s["s19"] > 66484000]:
    k = (pos >= s["s19"]) & (pos <= min(s["e19"], 66620000)); h = idx[s["hap"]]; d = {}
    for a in ARCH:
        g = z[a][k]; ok = g >= 0; allh = np.abs(HA[k][ok].astype(np.float32) - (g[ok] / 2.0)[:, None]).mean(0) * 1000; d[a] = float(allh[h]); d[a + "_partner"] = float(allh[h ^ 1])
        if a == "den": d["den_rank_pct"] = float((allh < allh[h]).mean() * 100); d["nsite"] = int(ok.sum()); d["median_all_haps"] = float(np.median(allh))
    o.append(dict(hap=s["hap"], span19=[s["s19"], s["e19"]], **d)); print(o[-1])
json.dump(o, open(T + "results/stageT_second_tract_perDENhap.json", "w"), indent=1)
