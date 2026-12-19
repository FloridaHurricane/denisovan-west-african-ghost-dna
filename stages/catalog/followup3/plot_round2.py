#!/usr/bin/env python3
"""Chart for follow-up 3 (round 2). UNTESTED HYPOTHESIS WORK."""
import json
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = "/workspace/ghost-dna/catalog/followup3/results/"
S = json.load(open(R + "sim_summary3.json")); M = S["models"]; real = S["real_catalog"]
ks = list(M)
short = [M[k]["label"].replace("Ghost to both: ", "Both: ").replace("Ghost to Africa: ", "Afr: ").replace(" at 200 ka", "") for k in ks]
fig, ax = plt.subplots(1, 3, figsize=(18, 7))
def col(k): return "#c44e52" if "both" in k else ("#4c72b0" if k.startswith("ghost_") else "#55a868")
y = range(len(ks))[::-1]
ax[0].barh(list(y), [M[k]["max_dbo10_africa_only"] for k in ks], color=[col(k) for k in ks])
ax[0].axvline(34.15, ls="--", c="k"); ax[0].set_title("Highest Africa-only divergence (diffs per 10 kb)\ndashed = block D 34.15")
ax[1].barh(list(y), [M[k]["per_genome_2.8Gb_clusters"]["ge34.15_den_type"] for k in ks], color=[col(k) for k in ks])
ax[1].axvline(12, ls="--", c="k"); ax[1].set_title("Denisovan-looking Africa-only stretches >=34.15\nper genome (dashed = real catalog, 12)")
for a, key, lab, rv in [(ax[2], None, None, None)]: pass
import numpy as np
yy = np.array(list(y)); h = 0.27
for i, (key, c, nm) in enumerate([("deep_den_type", "#9467bd", "Denisovan-looking"), ("deep_nea_type", "#ff7f0e", "Neanderthal-looking"), ("deep_neither", "#8c564b", "neither")]):
    ax[2].barh(yy + (1 - i) * h, [M[k]["per_genome_2.8Gb_clusters"][key] for k in ks], h, color=c, label=nm)
for v, nm in [(34, "real 34"), (20, "real 20"), (134, "real 134")]:
    ax[2].axvline(v, ls=":", c="k")
ax[2].set_title("Deep (>=20 per 10 kb) Africa-only stretches per genome\ndotted = real catalog 34 / 20 / 134"); ax[2].legend()
for a in ax: a.set_yticks(list(y)); a.set_yticklabels(short, fontsize=8)
fig.suptitle("Follow-up 3 (round 2 of the block D extreme-tail tests), 0.68 cM/Mb. Untested hypothesis.")
plt.tight_layout(); plt.savefig(R + "followup3_round2.png", dpi=110)
