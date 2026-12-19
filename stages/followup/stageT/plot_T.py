import sys, json, pickle
sys.path.insert(0, "/workspace/ghost-dna/followup/stageT")
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from scipy.cluster.hierarchy import dendrogram
T = "/workspace/ghost-dna/followup/stageT/"; SC = T + "scratch/"
res = json.load(open(T + "results/stageT_chr10_locus.json")); oth = json.load(open(T + "results/stageT_other_loci_perDENhap.json")); td = pickle.load(open(SC + "treedata.pkl", "rb"))
fig = plt.figure(figsize=(17, 12.5)); gs = GridSpec(3, 3, figure=fig, height_ratios=[1.05, 1.25, 1.0], hspace=0.42, wspace=0.28)
# A: track
ax = fig.add_subplot(gs[0, :2]); trk = res["track_10kb"]; x = np.array([t["start"] + 5000 for t in trk]) / 1e6
g = lambda k: np.array([t.get(k, np.nan) for t in trk])
ax.plot(x, g("D_den"), "-o", c="#c0392b", ms=3.5, label="D-clade haplotypes vs Altai Denisovan"); ax.plot(x, g("M_den"), "-o", c="#7f8c8d", ms=3.5, label="other haplotypes (M) vs Denisovan")
ax.plot(x, g("D_vin"), "--s", c="#2e86c1", ms=3, label="D-clade vs Vindija Neanderthal"); ax.plot(x, g("M_vin"), "--s", c="#1abc9c", ms=3, label="M vs Vindija")
ax.axvspan(66.424408, 66.458668, color="gold", alpha=0.25, label="D-diagnostic tract 66.4244-66.4587 Mb"); ax.axvspan(66.4238, 66.4838, ymin=0.96, ymax=1.0, color="k", alpha=0.7)
ax.text(66.4238, 0.985, "TRACE DEN span (6 Yoruba haplotypes)", transform=ax.get_xaxis_transform(), va="top", ha="left", fontsize=8, color="w", bbox=dict(fc="k", ec="none", pad=1)) if False else None
ax.set_xlabel("chr10 position, hg19 (Mb)"); ax.set_ylabel("mismatches per 10 kb\n(human-polymorphic sites called in archaic)"); ax.set_title("A. Where the Denisovan-like African haplotype class (D) differs from other haplotypes (M)", loc="left", fontsize=11, fontweight="bold"); ax.legend(fontsize=7.5, loc="upper right", ncol=2); ax.set_xlim(66.30, 66.62); ax.set_ylim(0, 62)
ax.text(0.01, 0.97, "black bar (top) = TRACE DEN span 66.4238-66.4838 Mb", transform=ax.transAxes, fontsize=7.5, va="top")
# C: D frequency
ax = fig.add_subplot(gs[0, 2]); kg = res["D_freq_by_pop"]; hg = res["hgdp_scores"]
labs = ["YRI", "LWK", "ESN", "MSL", "GWD", "ACB", "ASW"]; fr = [kg[p][0] / kg[p][1] for p in labs]; labs += ["EUR (5 pops)", "EAS (5 pops)", "SAS (5 pops)"]
sup = res["D_freq_by_sup"]; fr += [sup[s][0] / sup[s][1] for s in ("EUR", "EAS", "SAS")]
hl = ["San", "Mbuti", "Biaka", "Mandenka", "Yoruba"]; labs += ["HGDP " + h + " (n=%d)" % hg[h]["n"] for h in hl]; fr += [hg[h]["D_like"] / hg[h]["n"] for h in hl]
cols = ["#c0392b"] * 7 + ["#7f8c8d"] * 3 + ["#e67e22"] * 5; ax.barh(range(len(fr)), fr, color=cols); ax.set_yticks(range(len(fr))); ax.set_yticklabels(labs, fontsize=7.5); ax.invert_yaxis(); ax.set_xlabel("fraction of haplotypes in D class"); ax.set_title("B. D class is African-specific", loc="left", fontsize=11, fontweight="bold")
# tree + heatmap
sub = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1:, :2], width_ratios=[1.0, 0.07, 3.2], wspace=0.02)
axd = fig.add_subplot(sub[0, 0]); axc = fig.add_subplot(sub[0, 1]); axh = fig.add_subplot(sub[0, 2])
dn = dendrogram(td["Z"], orientation="left", ax=axd, no_labels=True, color_threshold=0, above_threshold_color="k"); order = td["order"]
gcol = {"TRACE-DEN": "#c0392b", "TRACE-Ghost": "#8e44ad", "D-clade (unlabelled)": "#e59866", "archaic": "#000000"}
def colfor(gn): 
    if gn in gcol: return gcol[gn]
    if gn.startswith("HGDP"): return "#27ae60"
    return "#bdc3c7"
leaves = dn["leaves"][::-1]; axd.invert_yaxis(); axd.set_xticks([]); pass
axc.imshow(np.array([[matplotlib.colors.to_rgb(colfor(td["grp"][i]))] for i in dn["leaves"]]), aspect="auto", origin="upper"); axc.axis("off")
Mx = td["M"]; ng = len(td["names"]) - 3; kgm = np.array([g in ("TRACE-DEN", "D-clade (unlabelled)") for g in td["grp"][:ng]]); fD_ = Mx[:ng][kgm].mean(0); fO_ = Mx[:ng][[g.startswith("1000G") for g in td["grp"][:ng]]].mean(0)
sel = (td["pos"] >= 66424408) & (td["pos"] <= 66458668) & (np.abs(fD_ - fO_) >= 0.6)
Mp = Mx[:, sel].copy(); flip = fD_[sel] < 0.5; Mp[:, flip] = 1 - Mp[:, flip]; M = Mp[np.array(dn["leaves"])]
axh.imshow(M, aspect="auto", cmap="Greys", vmin=0, vmax=1, interpolation="nearest", origin="upper"); axh.set_xlabel("%d sites that separate D from the other haplotypes (black = D-type allele, white = other allele)" % sel.sum(), fontsize=8)
nm = [td["names"][i] for i in dn["leaves"]]; ar = [k for k, n in enumerate(nm) if n.endswith("Neanderthal") or n.endswith("Denisovan")]
axh.set_yticks(ar); axh.set_yticklabels([nm[k].replace(" ", "\n", 1) for k in ar], fontsize=7); axh.yaxis.tick_right(); axh.set_xticks([])
axd.set_ylabel("142 haplotypes + 3 archaic genomes", fontsize=8)
import matplotlib.patches as mp
axh.legend(handles=[mp.Patch(color=c, label=l) for l, c in [("TRACE-DEN (Yoruba)", "#c0392b"), ("TRACE-Ghost (YRI/LWK/EUR/SAS)", "#8e44ad"), ("D class, unlabelled", "#e59866"), ("HGDP San/Mbuti/Biaka/Mandenka", "#27ae60"), ("other 1000G (M)", "#bdc3c7"), ("archaic", "#000000")]], fontsize=7, loc="lower center", bbox_to_anchor=(0.5, -0.20), ncol=3, frameon=False)
fig.text(0.125, 0.645, "C. Haplotype tree and alleles in the tract", fontsize=11, fontweight="bold")
# D: distances to archaics
ax = fig.add_subplot(gs[1, 2]); da = res["arch_mismatch_frac_over_called_sites"]; w = 0.35; names = ["Altai Neanderthal", "Vindija", "Altai Denisovan"]; keys = ["alt", "vin", "den"]
ax.bar(np.arange(3) - w / 2, [da["M"][k] * 1000 for k in keys], w, color="#7f8c8d", label="M (other haplotypes, n=%d)" % res["n_M"]); ax.bar(np.arange(3) + w / 2, [da["D"][k] * 1000 for k in keys], w, color="#c0392b", label="D class (n=%d)" % res["n_D"])
ax.set_xticks(range(3)); ax.set_xticklabels(names, fontsize=8); ax.set_ylabel("mismatches per 1,000 called sites\n(60-kb core, 66.424-66.484 Mb)"); ax.set_ylim(0, 108); ax.legend(fontsize=8, loc="upper center"); ax.set_title("D. Each class is close to one archaic genome", loc="left", fontsize=11, fontweight="bold")
# F: per TRACE-DEN individual best-hap distance to Den, three loci
ax = fig.add_subplot(gs[2, 2]); pts = []
for s, v in res["DEN_individuals"].items():
    if s.startswith("HG"): continue
    pts.append(("chr10:66.42 Mb", s, min(v["dist_to_Den_per1000"])))
for nm_, lab in (("chr1_153", "chr1:153.47 Mb"), ("chr10_122", "chr10:122.42 Mb")):
    for r in oth[nm_]: pts.append((lab, r["hap"].split(".")[0], min(r["den"], r["partner_dDen"])))
locs = ["chr10:66.42 Mb", "chr1:153.47 Mb", "chr10:122.42 Mb"]
for i, l in enumerate(locs):
    v = [p[2] for p in pts if p[0] == l]; ax.scatter(np.full(len(v), i) + np.linspace(-0.12, 0.12, len(v)), v, c="#c0392b", s=45, zorder=3)
ax.axhline(40, c="grey", ls=":"); ax.text(2.45, 41, "Denisovan-affine (<40)", fontsize=7, ha="right"); ax.set_xticks(range(3)); ax.set_xticklabels(locs, fontsize=8); ax.set_ylabel("mismatches per 1,000 sites to Denisovan\n(closer of the two haplotypes)"); ax.set_ylim(0, 110)
ax.set_title("E. TRACE-DEN individuals: do they carry\na Denisovan-affine haplotype?", loc="left", fontsize=10.5, fontweight="bold")
fig.suptitle("Stage T: chr10:66.4-66.5 Mb (hg19) cluster - untested hypothesis; data: 1000 Genomes phase 3, HGDP/gnomAD, MPI-EVA archaic VCFs; TRACE labels from Zhang et al. 2026 (Zenodo 19685110)", fontsize=10.5, y=0.985)
import os; os.makedirs("/workspace/ghost-dna/followup/plots", exist_ok=True); fig.savefig("/workspace/ghost-dna/followup/plots/stageT_chr10_locus.png", dpi=110, bbox_inches="tight"); print("saved")
