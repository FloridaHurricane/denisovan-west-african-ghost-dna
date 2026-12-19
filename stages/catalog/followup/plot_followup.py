#!/usr/bin/env python3
"""One summary chart for the catalog follow-up checks. UNTESTED HYPOTHESIS WORK."""
import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
FU = "/workspace/ghost-dna/catalog/followup/"; RES = FU + "results/"
fig, ax = plt.subplots(2, 2, figsize=(15, 10.5))
# A: long-read screen
L = json.load(open(RES + "check1_longread.json"))
def cat(x):
    sv = x.get("sv_carrier_associated", [])
    indel = [s for s in sv if s["type"] in ("DEL", "INS") and abs(s["len"]) >= 50]
    return indel
labs = [];
for x in L:
    ind = cat(x); spec = [s for s in ind if s["noncarrier"] == 0]
    labs.append("carrier indel" if spec else ("indel also in non-carriers" if ind else "clean"))
order = sorted(range(len(L)), key=lambda i: (L[i]["group"], -(L[i]["age"] or 0)))
col = {"clean": "#4c9f70", "carrier indel": "#e08a1e", "indel also in non-carriers": "#c9c9c9"}
a = ax[0, 0]
names = []
for j, i in enumerate(order):
    x = L[i]; a.barh(j, x["n_carriers"], color=col[labs[i]])
    names.append(f"chr{x['ch']}:{x['pos0']/1e6:.2f} {'%.1f Ma'%x['age'] if x['age'] else ''}")
a.set_yticks(range(len(order))); a.set_yticklabels(names, fontsize=7); a.invert_yaxis()
a.set_xlabel("carrier haplotypes in HPRC Release 2 (of 464)")
a.set_title("Check 1: long-read screen of 28 deep stretches\nno carrier-only inversion; orange = insertion/deletion carried with the stretch", fontsize=10)
from matplotlib.patches import Patch
a.legend(handles=[Patch(color=col[k], label=k) for k in col], fontsize=8, loc="lower right")
# B: ratio simulation
d = json.load(open(RES + "check2_ratio_sim.json"))
b = ax[0, 1]
sc = list(d); xs = np.arange(len(sc))
den = [d[s]["summary"]["strict_africa_only_1.5pct"].get("Den", 0) + d[s]["summary"]["strict_africa_only_1.5pct"].get("DenLean", 0) for s in sc]
nea = [d[s]["summary"]["strict_africa_only_1.5pct"].get("Nea", 0) + d[s]["summary"]["strict_africa_only_1.5pct"].get("NeaLean", 0) for s in sc]
b.bar(xs - 0.2, den, 0.4, label="Denisovan-type deep stretches", color="#c0392b")
b.bar(xs + 0.2, nea, 0.4, label="Neanderthal-type deep stretches", color="#2c6fbb")
b.axhline(0)
b.set_xticks(xs); b.set_xticklabels([s.replace("ILS_", "").replace("NeaFlow2pct", "2% Nea flow").replace("noNeaFlow", "no flow").replace("_", "\n") for s in sc], fontsize=8)
b.set_ylabel("deep Africa-only stretches in 750 Mb simulated")
b.set_title("Check 2: shared-ancestry simulation (150 x 5 Mb per case)\nreal catalog: 34 Denisovan-only vs 20 Neanderthal-only; strict/relaxed/no outside filter gave identical counts", fontsize=10)
b.legend(fontsize=8)
b.text(0.02, 0.95, "check (b): 0 simulated Denisovan-type\nAfrica-only stretches as divergent as\nblock D (34.2 diffs/10 kb; max sim 29.4)", transform=b.transAxes, va="top", fontsize=8, bbox=dict(fc="#fff8dc", ec="#999"))
# C: ghost stretches across African groups
rows = [json.loads(l) for l in open(RES + "check3b_neither_freq.jsonl")]
ok = [r for r in rows if r["status"] == "ok"]
G = ["1KG_YRI", "1KG_ESN", "1KG_GWD", "1KG_MSL", "1KG_LWK", "1KG_ASW", "1KG_ACB", "HGDP_Mandenka", "HGDP_Yoruba", "HGDP_BantuKenya", "HGDP_BantuSouthAfrica", "HGDP_Biaka", "HGDP_Mbuti", "HGDP_San"]
M = np.array([[r["freq"][g][2] for g in G] for r in ok])
M = M[np.argsort(-M.mean(1))]
c = ax[1, 0]
im = c.imshow(M, aspect="auto", cmap="viridis", vmin=0, vmax=0.5, interpolation="nearest")
c.set_xticks(range(len(G))); c.set_xticklabels([g.replace("1KG_", "").replace("HGDP_", "") for g in G], rotation=60, ha="right", fontsize=8)
c.set_ylabel(f"{len(ok)} verified 'neither' stretches")
c.set_title("Check 3: how common each verified 'neither' stretch is in African groups\nevery stretch is found in at least 10 of 14 groups: spread across Africa, not tied to one region", fontsize=10)
plt.colorbar(im, ax=c, label="fraction of copies carrying the stretch")
# D: Tajima's D around block D
C = json.load(open(RES + "checkC_blockD_selection.json"))
e = ax[1, 1]
w = C["windows"]; x = [(r["start"] + 5000) / 1e6 for r in w]
for k, lab, cl in (("AFR_all", "all Africans", "#c0392b"), ("AFR_noncarriers", "Africans without the D version", "#e08a1e"), ("nonAFR_EUR_EAS_SAS", "Europeans + East & South Asians", "#2c6fbb")):
    e.plot(x, [r[k] for r in w], "o-", ms=3, label=lab, color=cl)
e.axvspan(66424408 / 1e6, 66458668 / 1e6, color="#bbbbbb", alpha=0.4, label="block D")
e.axhline(0, color="k", lw=0.6)
e.set_xlabel("hg19 chr10 position (Mb)"); e.set_ylabel("Tajima's D (10-kb windows)")
e.set_title("Check (c): Tajima's D around chr10 block D (1000 Genomes)\nblock D in Africans %.2f: a bit higher than its neighbours, but not positive" % C["blockD_exact"]["AFR_all"], fontsize=10)
e.legend(fontsize=8, loc="lower right")
fig.suptitle("Catalog follow-up checks (untested hypotheses; open data only)", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(FU + "catalog_followup_checks.png", dpi=130)
print("saved")
