#!/usr/bin/env python3
"""Summaries and one chart for follow-up 2. UNTESTED HYPOTHESIS WORK."""
import json, collections, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
F2 = "/workspace/ghost-dna/catalog/followup2/"
d = json.load(open(F2 + "results/sim_followup2.json"))
LABEL = {"panmictic_baseline_Z11": "Plain shared ancestry\n(baseline, Z11)",
         "ragsdale_continuous_migration": "Ragsdale 2023\ncontinuous migration",
         "ragsdale_merger_with_stem_migration": "Ragsdale 2023\nmerger + stem migration",
         "ragsdale_single_origin": "Ragsdale 2023\nsingle origin",
         "cousins2025_structured_split1.5Ma_merge290ka_80_20": "Cousins et al. 2025\nsplit 1.5 Ma, merge 290 ka, 80:20",
         "ghost_split2Ma_mix5pct_200ka": "Ghost group\nsplit 2 Ma, 5% at 200 ka",
         "ghost_split1.5Ma_mix10pct_100ka": "Ghost group\nsplit 1.5 Ma, 10% at 100 ka",
         "ghost_split3Ma_mix3pct_300ka": "Ghost group\nsplit 3 Ma, 3% at 300 ka",
         "ghost_split5Ma_mix1pct_500ka": "Ghost group\nsplit 5 Ma, 1% at 500 ka"}
order = list(LABEL)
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
S = {}
for k in order:
    v = d[k]; dw = v["deep_windows"]; hits = v["hit_windows_ge34.15_africa_only"]
    ao = [x for x in dw if x["f_ooa"] <= 0.015]
    scale = 2800.0 / v["Mb_simulated"]
    den_hits = [x for x in hits if x["type"] in ("Den", "DenLean")]
    S[k] = {
        "label": LABEL[k].replace("\n", " "), "Mb_simulated": v["Mb_simulated"], "windows_evaluated": v["windows_evaluated"],
        "max_dbo10_africa_only": v["max_dbo10_africa_only"],
        "africa_only_ge34.15_windows": len(hits), "africa_only_ge34.15_clusters": clusters(hits),
        "types_africa_only_ge34.15": v["types_africa_only_ge34.15"],
        "africa_only_den_type_ge34.15_windows": len(den_hits),
        "africa_only_den_type_ge34.15_freq10to15_windows": sum(1 for x in den_hits if 0.10 <= x["f_afr"] <= 0.15),
        "africa_only_den_type_ge34.15_details": [{"type": x["type"], "f_afr": x["f_afr"], "dbo10": x["dbo10"]} for x in den_hits],
        "max_dbo10_africa_only_den_type_deep": round(max([x["dbo10"] for x in ao if x["type"] in ("Den", "DenLean")] or [0]), 2),
        "deep_africa_only_clusters": clusters(ao),
        "genomewide_clusters_2.8Gb": {
            "deep_africa_only_all_types": round(clusters(ao) * scale, 1),
            "deep_africa_only_den_type": round(clusters([x for x in ao if x["type"] in ("Den", "DenLean")]) * scale, 1),
            "deep_africa_only_nea_type": round(clusters([x for x in ao if x["type"] in ("Nea", "NeaLean")]) * scale, 1),
            "deep_africa_only_neither": round(clusters([x for x in ao if x["type"] == "Neither"]) * scale, 1),
            "deep_africa_only_both": round(clusters([x for x in ao if x["type"] == "Both"]) * scale, 1),
            "africa_only_ge34.15_all_types": round(clusters(hits) * scale, 1),
            "africa_only_den_type_ge34.15": round(clusters(den_hits) * scale, 1),
            "africa_only_den_type_ge34.15_freq10to15": round(clusters([x for x in den_hits if 0.10 <= x["f_afr"] <= 0.15]) * scale, 1),
        },
    }
# real counts
T = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/results/tier2_verified.jsonl")]
N = [json.loads(l) for l in open("/workspace/ghost-dna/catalog/followup/results/check3_neither_tier2.jsonl")]
ids = {r["id"] for r in T}; allr = T + [r for r in N if r["id"] not in ids]
def cnt(vs, thr=None, fr=False):
    L = [r for r in allr if r["verdict"] in vs]
    if thr: L = [r for r in L if r["d_blk_ord"] >= thr]
    if fr: L = [r for r in L if 0.10 <= r["f_blk_afr"] <= 0.15]
    return len(L)
real = {"verified_denisovan_only": cnt(["Verified-Denisovan-derived"]), "verified_neanderthal_only": cnt(["Verified-Neanderthal-derived"]),
        "verified_neither": cnt(["Verified-Deep-Ghost"]), "verified_both": cnt(["Verified-Both-archaic"]),
        "ge34.15": {"denisovan_only": cnt(["Verified-Denisovan-derived"], 34.15), "neanderthal_only": cnt(["Verified-Neanderthal-derived"], 34.15),
                    "neither": cnt(["Verified-Deep-Ghost"], 34.15), "both": cnt(["Verified-Both-archaic"], 34.15)},
        "ge34.15_freq10to15": {"denisovan_only": cnt(["Verified-Denisovan-derived"], 34.15, True), "neanderthal_only": cnt(["Verified-Neanderthal-derived"], 34.15, True),
                    "neither": cnt(["Verified-Deep-Ghost"], 34.15, True), "both": cnt(["Verified-Both-archaic"], 34.15, True)}}
json.dump({"note": "UNTESTED HYPOTHESIS WORK. dbo10 = differences per 10 kb between the stretch and ordinary African copies. Clusters = overlapping 34-kb windows merged (within 2 steps). Genome-wide = clusters scaled from 750 Mb to 2.8 Gb.",
           "models": S, "real_catalog": real}, open(F2 + "results/sim_summary.json", "w"), indent=1)
for k in order:
    s = S[k]; print(k, s["max_dbo10_africa_only"], s["africa_only_ge34.15_clusters"], s["types_africa_only_ge34.15"], s["africa_only_den_type_ge34.15_windows"], s["africa_only_den_type_ge34.15_freq10to15_windows"], s["genomewide_clusters_2.8Gb"])
print(real)

# mutation summary
m = json.load(open(F2 + "results/mut_local_divergence.json"))
bl = m["baseline_windows"]
M = {}
for key in ["d_HC", "d_HG", "d_CG", "d_HO"]:
    v = np.array([b[key] for b in bl])
    M[key] = {"baseline_mean": round(float(v.mean()), 5), "baseline_sd": round(float(v.std()), 5),
              "blockD": m["blockD"][key], "blockD_over_baseline": round(m["blockD"][key] / float(v.mean()), 3),
              "blockD_baseline_percentile": round(float((v < m["blockD"][key]).mean()), 3),
              "flanks_100kb": m["flanks_100kb"][key], "flanks_100kb_over_baseline": round(m["flanks_100kb"][key] / float(v.mean()), 3),
              "flanks_1Mb": m["flanks_1Mb_excl_100kb"][key], "flanks_1Mb_over_baseline": round(m["flanks_1Mb_excl_100kb"][key] / float(v.mean()), 3)}
M["needed_ratio_to_close_gap_29.4_to_34.15"] = round(34.15 / 29.4, 3)
json.dump(M, open(F2 + "results/mut_summary.json", "w"), indent=1)
print(json.dumps(M, indent=0))

# chart
fig, ax = plt.subplots(1, 3, figsize=(19, 7.2), gridspec_kw={"width_ratios": [1.25, 1.1, 0.8]})
a = ax[0]
x = np.arange(len(order))
mx = [S[k]["max_dbo10_africa_only"] for k in order]
mxden = [S[k]["max_dbo10_africa_only_den_type_deep"] for k in order]
a.bar(x - 0.2, mx, 0.4, color="#7a7a7a", label="most divergent Africa-only stretch, any type")
a.bar(x + 0.2, mxden, 0.4, color="#c0392b", label="most divergent Africa-only Denisovan-type stretch")
a.axhline(34.15, color="k", ls="--", lw=1.2); a.text(len(order) - 0.5, 34.6, "block D: 34.15 per 10 kb", ha="right", fontsize=9)
a.axhline(29.4, color="#555", ls=":", lw=1); a.text(0, 25.6, "earlier baseline max 29.4", fontsize=8, color="#333")
a.set_xticks(x); a.set_xticklabels([LABEL[k] for k in order], rotation=40, ha="right", fontsize=8)
a.set_ylabel("differences per 10 kb vs ordinary African copies"); a.set_ylim(0, 50)
a.set_title("How divergent do Africa-only stretches get?\n(750 Mb simulated per model, 0.68 cM/Mb, real sample sizes)", fontsize=10)
a.legend(fontsize=8, loc="upper left")
b = ax[1]
g = [S[k]["genomewide_clusters_2.8Gb"] for k in order]
b.bar(x - 0.3, [q["africa_only_ge34.15_all_types"] for q in g], 0.3, color="#7a7a7a", label="as divergent as block D, any type")
b.bar(x, [q["africa_only_den_type_ge34.15"] for q in g], 0.3, color="#c0392b", label="as divergent as block D, Denisovan-type")
b.bar(x + 0.3, [q["deep_africa_only_all_types"] for q in g], 0.3, color="#9ecae1", label="all deep (>=20 per 10 kb) Africa-only stretches")
realall = real["ge34.15"]["denisovan_only"] + real["ge34.15"]["neanderthal_only"] + real["ge34.15"]["neither"] + real["ge34.15"]["both"]
b.axhline(real["ge34.15"]["denisovan_only"], color="#c0392b", ls="--", lw=1); b.set_ylim(0.5, 60000); b.text(0, 22, "real: 12 Denisovan-only as divergent as block D", color="#c0392b", fontsize=8)
b.set_yscale("symlog"); b.set_ylabel("expected stretches per genome (2.8 Gb), log scale")
b.set_xticks(x); b.set_xticklabels([LABEL[k] for k in order], rotation=40, ha="right", fontsize=8)
b.set_title("Genome-wide prediction vs real catalog\nreal deep counts: 34 Denisovan-only, 20 Neanderthal-only, 134 neither", fontsize=10)
b.legend(fontsize=8, loc="upper left")
c = ax[2]
keys = ["d_HC", "d_HG", "d_CG", "d_HO"]; names = ["human–\nchimp", "human–\ngorilla", "chimp–\ngorilla", "human–\norangutan"]
xx = np.arange(len(keys))
c.bar(xx - 0.27, [M[k]["blockD_over_baseline"] for k in keys], 0.27, color="#c0392b", label="block D")
c.bar(xx, [M[k]["flanks_100kb_over_baseline"] for k in keys], 0.27, color="#e08a1e", label="flanks ±100 kb")
c.bar(xx + 0.27, [M[k]["flanks_1Mb_over_baseline"] for k in keys], 0.27, color="#2c6fbb", label="flanks ±1 Mb")
c.axhline(1.0, color="k", lw=0.8)
c.axhline(34.15 / 29.4, color="#6a1b9a", ls="--", lw=1.2); c.text(-0.45, 34.15 / 29.4 + 0.01, "needed to close the gap: ×1.16", color="#6a1b9a", fontsize=8)
c.set_xticks(xx); c.set_xticklabels(names, fontsize=9); c.set_ylim(0, 1.4)
c.set_ylabel("divergence ÷ genome-wide baseline (60 windows)")
c.set_title("Local ape divergence around block D\n(Ensembl EPO primate alignments)", fontsize=10)
c.legend(fontsize=8, loc="lower right")
fig.suptitle("Why is chr10 block D so divergent? Structured ancestry vs local mutation rate (untested hypotheses, open data)", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(F2 + "followup2_blockD_extreme_tail.png", dpi=130)
print("chart saved")
