import sys, json
sys.path.insert(0, "/workspace/ghost-dna/followup/stageT")
from lib_T import *
res = {}
for nm in ("chr1_153", "chr10_122"):
    z = load(nm); pos = z["pos"]; HA = unpack(z).astype(np.int8); o = []
    # benchmark: Den-affinity of every hap over the union span of DEN segs
    for s in [s for s in P["regions"][nm]["segs"] if s["label"] == "DEN"]:
        k = (pos >= s["s19"]) & (pos <= s["e19"]); h = idx[s["hap"]]
        dd = {}
        for a in ARCH:
            g = z[a][k]; ok = g >= 0; f = g[ok] / 2.0
            dd[a] = float(np.abs(HA[k][ok].astype(np.float32) - f[:, None]).mean(0)[h] * 1000)
            if a == "den":
                allh = np.abs(HA[k][ok].astype(np.float32) - f[:, None]).mean(0) * 1000; dd["den_rank_pct_all_haps"] = float((allh < allh[h]).mean() * 100); dd["frac_haps_with_dDen_below_40"] = float((allh < 40).mean()); dd["nsite"] = int(ok.sum())
        # same for partner
        hp = h ^ 1; g = z["den"][k]; ok = g >= 0; allh = np.abs(HA[k][ok].astype(np.float32) - (g[ok] / 2.0)[:, None]).mean(0) * 1000; dd["partner_dDen"] = float(allh[hp])
        o.append(dict(hap=s["hap"], pop=s["pop"], span19=[s["s19"], s["e19"]], **dd))
    res[nm] = o; [print(nm, r) for r in o]
json.dump(res, open(T + "results/stageT_other_loci_perDENhap.json", "w"), indent=1)
