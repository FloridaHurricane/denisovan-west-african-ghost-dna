#!/usr/bin/env python3
"""Summary table and one chart for follow-up 3 (round 2 of the block D extreme-tail tests). UNTESTED HYPOTHESIS WORK."""
import json, collections, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F3 = "/workspace/ghost-dna/catalog/followup3/"; F2 = "/workspace/ghost-dna/catalog/followup2/results/"
d = json.load(open(F3 + "results/sim_followup3.json"))
d2 = json.load(open(F2 + "sim_followup2.json"))
LABEL = {
 "panmictic_baseline_Z11": "Plain shared ancestry (baseline)",
 "ghostboth_split2Ma_den5pct_350ka_afr2pct_150ka": "Ghost to both: split 2 Ma, 5% to Denisovan 350 ka, 2% to Africa 150 ka",
 "ghostboth_split3Ma_den10pct_350ka_afr1pct_150ka": "Ghost to both: split 3 Ma, 10% to Denisovan 350 ka, 1% to Africa 150 ka",
 "ghostboth_split4Ma_den20pct_350ka_afr0.5pct_150ka": "Ghost to both: split 4 Ma, 20% to Denisovan 350 ka, 0.5% to Africa 150 ka",
 "ghostboth_split1.5Ma_den5pct_300ka_afr3pct_250ka": "Ghost to both: split 1.5 Ma, 5% to Denisovan 300 ka, 3% to Africa 250 ka",
 "ghost_split2Ma_mix0.1pct_200ka": "Ghost to Africa: split 2 Ma, 0.1% at 200 ka",
 "ghost_split2Ma_mix0.25pct_200ka": "Ghost to Africa: split 2 Ma, 0.25% at 200 ka",
 "ghost_split2Ma_mix0.5pct_200ka": "Ghost to Africa: split 2 Ma, 0.5% at 200 ka",
 "ghost_split2Ma_mix5pct_200ka": "Ghost to Africa: split 2 Ma, 5% at 200 ka (followup2)",
 "ghost_split4Ma_mix0.1pct_200ka": "Ghost to Africa: split 4 Ma, 0.1% at 200 ka",
 "ghost_split4Ma_mix0.25pct_200ka": "Ghost to Africa: split 4 Ma, 0.25% at 200 ka",
 "ghost_split4Ma_mix0.5pct_200ka": "Ghost to Africa: split 4 Ma, 0.5% at 200 ka",
 "cousins2025_structured_split1.5Ma_merge290ka_80_20": "Cousins et al. 2025 (followup2, 150 runs)",
 "cousins2025_x3": "Cousins et al. 2025 (450 runs)",
}
def clusters(L):
    by = collections.defaultdict(list)
    for x in L: by[x["rep"]].append(x["w"])
    n = 0
    for ws in by.values():
        prev = None
        for w in sorted(ws):
            if prev is None or w - prev > 2: n += 1
            prev = w
    return n
def summ(v):
    dw = v["deep_windows"]; hits = v["hit_windows_ge34.15_africa_only"]
    ao = [x for x in dw if x["f_ooa"] <= 0.015]
    scale = 2800.0 / v["Mb_simulated"]
    den_hits = [x for x in hits if x["type"] in ("Den", "DenLean")]
    denf = [x for x in den_hits if 0.10 <= x["f_afr"] <= 0.15]
    typ = lambda L, ts: [x for x in L if x["type"] in ts]
    return {
        "reps_5Mb": v["reps_5Mb"], "Mb_simulated": v["Mb_simulated"], "windows_evaluated": v["windows_evaluated"],
        "max_dbo10_africa_only": v["max_dbo10_africa_only"],
        "max_dbo10_africa_only_den_type_deep": round(max([x["dbo10"] for x in typ(ao, ("Den", "DenLean"))] or [0]), 2),
        "africa_only_ge34.15_windows": len(hits), "africa_only_ge34.15_clusters": clusters(hits),
        "types_africa_only_ge34.15_windows": v["types_africa_only_ge34.15"],
        "africa_only_den_type_ge34.15_windows": len(den_hits),
        "africa_only_den_type_ge34.15_freq10to15_windows": len(denf),
        "den_type_hits_details": [{"type": x["type"], "f_afr": x["f_afr"], "dbo10": x["dbo10"]} for x in den_hits],
        "deep_africa_only_types_windows": v["deep_africa_only_types"],
        "per_genome_2.8Gb_clusters": {
            "deep_africa_only_all_types": round(clusters(ao) * scale, 1),
            "deep_den_type": round(clusters(typ(ao, ("Den", "DenLean"))) * scale, 1),
            "deep_nea_type": round(clusters(typ(ao, ("Nea", "NeaLean"))) * scale, 1),
            "deep_neither": round(clusters(typ(ao, ("Neither",))) * scale, 1),
            "deep_both": round(clusters(typ(ao, ("Both",))) * scale, 1),
            "ge34.15_all_types": round(clusters(hits) * scale, 1),
            "ge34.15_den_type": round(clusters(den_hits) * scale, 1),
            "ge34.15_nea_type": round(clusters(typ(hits, ("Nea", "NeaLean"))) * scale, 1),
            "ge34.15_neither": round(clusters(typ(hits, ("Neither",))) * scale, 1),
            "ge34.15_both": round(clusters(typ(hits, ("Both",))) * scale, 1),
            "ge34.15_den_type_freq10to15": round(clusters(denf) * scale, 1),
        },
    }
S = {}
for k in ["panmictic_baseline_Z11", "ghost_split2Ma_mix5pct_200ka", "cousins2025_structured_split1.5Ma_merge290ka_80_20"]:
    S[k] = summ(d2[k]); S[k]["source"] = "followup2"
for k, v in d.items():
    kk = "cousins2025_x3" if k.startswith("cousins") else k
    S[kk] = summ(v); S[kk]["source"] = "followup3"
for k in S: S[k]["label"] = LABEL.get(k, k)
real = json.load(open(F2 + "sim_summary.json"))["real_catalog"]
json.dump({"note": "UNTESTED HYPOTHESIS WORK. Same metrics as followup2. Clusters = overlapping 34-kb windows merged; per-genome = clusters scaled to 2.8 Gb.",
           "models": S, "real_catalog": real}, open(F3 + "results/sim_summary3.json", "w"), indent=1)
for k, s in S.items():
    g = s["per_genome_2.8Gb_clusters"]
    print(f"{k:55s} runs {s['reps_5Mb']:3d} maxAO {s['max_dbo10_africa_only']:5.2f} maxDen {s['max_dbo10_africa_only_den_type_deep']:5.2f} ge34 {s['africa_only_ge34.15_clusters']:3d} types {s['types_africa_only_ge34.15_windows']} den {s['africa_only_den_type_ge34.15_windows']} denF {s['africa_only_den_type_ge34.15_freq10to15_windows']} | pg deep D/N/neither/both {g['deep_den_type']}/{g['deep_nea_type']}/{g['deep_neither']}/{g['deep_both']} | pg ge34 all/D/N/neither/both {g['ge34.15_all_types']}/{g['ge34.15_den_type']}/{g['ge34.15_nea_type']}/{g['ge34.15_neither']}/{g['ge34.15_both']}")
print(real)
