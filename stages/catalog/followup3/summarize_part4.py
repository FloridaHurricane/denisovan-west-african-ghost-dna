#!/usr/bin/env python3
"""Part 4: low-recombination reruns (0.05 and 0 cM/Mb, 3 Gb each) plus block D age calibrations. UNTESTED HYPOTHESIS WORK."""
import json, collections
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
exec(open("summarize3.py").read().split("S = {}")[0].split("d = json.load")[0])  # imports
src = open("summarize3.py").read()
exec(src[src.index("def clusters"):src.index("S = {}")])
F3 = "/workspace/ghost-dna/catalog/followup3/results/"
S3 = json.load(open(F3 + "sim_summary3.json"))
files = {"0.68": None, "0.05": json.load(open(F3 + "sim_followup3_r0.05.json")), "0": json.load(open(F3 + "sim_followup3_r0.json"))}
d2 = json.load(open("/workspace/ghost-dna/catalog/followup2/results/sim_followup2.json"))
d3 = json.load(open(F3 + "sim_followup3.json"))
models = ["ragsdale_merger_with_stem_migration", "ragsdale_continuous_migration",
          "cousins2025_structured_split1.5Ma_merge290ka_80_20", "ghostboth_split3Ma_den10pct_350ka_afr1pct_150ka"]
LABEL = {"ragsdale_merger_with_stem_migration": "Ragsdale 2023 merger with stem migration",
         "ragsdale_continuous_migration": "Ragsdale 2023 continuous migration",
         "cousins2025_structured_split1.5Ma_merge290ka_80_20": "Cousins, Scally & Durbin 2025",
         "ghostboth_split3Ma_den10pct_350ka_afr1pct_150ka": "Ghost to both: split 3 Ma, 10% to Denisovan 350 ka, 1% to Africa 150 ka"}
out = {}
for m in models:
    for rec in ["0.68", "0.05", "0"]:
        if rec == "0.68":
            v = d3.get(m) or d2.get(m)
            if m.startswith("cousins") and m in d3: v = d3[m]
        else:
            v = files[rec].get(m)
        if v is None: continue
        s = summ(v); s["label"] = LABEL[m]; s["recomb_cM_per_Mb"] = float(rec)
        out[f"{m}|r{rec}"] = s
ages = json.load(open(F3 + "blockD_ages_calibration.json"))
res = {"note": "UNTESTED HYPOTHESIS WORK. Part 4: same metrics as followup2/3. Clusters = overlapping 34-kb windows merged; per-genome = clusters scaled to 2.8 Gb. 600 runs x 5 Mb = 3 Gb per model per low rate.",
       "models": out, "real_catalog": S3["real_catalog"], "blockD_ages": ages}
json.dump(res, open(F3 + "part4_summary.json", "w"), indent=1)
for k, s in out.items():
    g = s["per_genome_2.8Gb_clusters"]
    print(f"{k:70s} Mb {s['Mb_simulated']:6.0f} maxAO {s['max_dbo10_africa_only']:5.2f} maxDen {s['max_dbo10_africa_only_den_type_deep']:5.2f} ge34cl {s['africa_only_ge34.15_clusters']:4d} denW {s['africa_only_den_type_ge34.15_windows']:3d} denF {s['africa_only_den_type_ge34.15_freq10to15_windows']:3d} | pg deep D/N/neither/both {g['deep_den_type']}/{g['deep_nea_type']}/{g['deep_neither']}/{g['deep_both']} | pg ge34 all/D/N/neither/both {g['ge34.15_all_types']}/{g['ge34.15_den_type']}/{g['ge34.15_nea_type']}/{g['ge34.15_neither']}/{g['ge34.15_both']} | pg denF {g['ge34.15_den_type_freq10to15']}")
print(S3["real_catalog"])
# chart
fig, ax = plt.subplots(1, 3, figsize=(17, 5.5))
recs = ["0.68", "0.05", "0"]; cols = {"0.68": "#999999", "0.05": "#4c72b0", "0": "#c44e52"}
import numpy as np
x = np.arange(len(models)); w = 0.26
for i, rec in enumerate(recs):
    vals = [out.get(f"{m}|r{rec}", {}).get("max_dbo10_africa_only", np.nan) for m in models]
    ax[0].bar(x + (i - 1) * w, vals, w, color=cols[rec], label=f"{rec} cM/Mb")
    vals = [out.get(f"{m}|r{rec}", {}).get("per_genome_2.8Gb_clusters", {}).get("ge34.15_den_type", np.nan) for m in models]
    ax[1].bar(x + (i - 1) * w, vals, w, color=cols[rec], label=f"{rec} cM/Mb")
    vals = [out.get(f"{m}|r{rec}", {}).get("per_genome_2.8Gb_clusters", {}).get("deep_den_type", np.nan) for m in models]
    ax[2].bar(x + (i - 1) * w, vals, w, color=cols[rec], label=f"{rec} cM/Mb")
short = ["Ragsdale\nmerger+stem", "Ragsdale\ncontinuous", "Cousins\n2025", "Ghost to both\nsplit 3 Ma"]
ax[0].axhline(34.15, ls="--", c="k"); ax[0].text(-0.4, 34.8, "block D = 34.15", fontsize=9)
ax[0].set_title("Highest Africa-only divergence\n(differences per 10 kb)"); 
ax[1].axhline(12, ls="--", c="k"); ax[1].text(-0.4, 12.5, "real catalog: 12", fontsize=9)
ax[1].set_title("Predicted Denisovan-looking Africa-only stretches\nper genome at >=34.15 per 10 kb")
ax[2].axhline(34, ls="--", c="k"); ax[2].text(-0.4, 35, "real catalog: 34", fontsize=9)
ax[2].set_title("Predicted deep (>=20 per 10 kb) Denisovan-looking\nAfrica-only stretches per genome")
for a in ax: a.set_xticks(x); a.set_xticklabels(short); a.legend()
fig.suptitle("Part 4: block D extreme-tail tests at low recombination (3 Gb per model at 0.05 and 0 cM/Mb). Untested hypothesis.", fontsize=12)
plt.tight_layout(); plt.savefig(F3 + "part4_low_recombination.png", dpi=110)
