#!/usr/bin/env python3
"""GD-78 figure: 134 'neither' (mystery) stretches vs 34 Denisovan-looking stretches. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
O = "/workspace/ghost-dna/catalog/mystery_134/"; CAT = "/workspace/ghost-dna/catalog/"
t = list(csv.DictReader(open(O + "mystery_134_table.tsv"), delimiter="\t"))
d = list(csv.DictReader(open(CAT + "traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t"))
S = json.load(open(O + "summary_mystery_134.json"))
T2 = {json.loads(l)["id"]: json.loads(l) for l in open(CAT + "results/tier2_verified.jsonl")}
f = lambda rows, k: np.array([float(r[k]) for r in rows if r[k] not in ("", "None")])
C1, C2 = "#7b5ea7", "#d9822b"
rng = np.random.default_rng(3)
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(2, 2, figsize=(13.5, 10.2))

def two_groups(a, m, dd, xlabel, title, log=False, note=None):
    data = [m, dd]; cols = [C1, C2]
    parts = a.violinplot(data, positions=[1, 2], widths=0.75, showextrema=False)
    for pc, c in zip(parts["bodies"], cols): pc.set_facecolor(c); pc.set_alpha(0.25); pc.set_edgecolor(c)
    for i, (v, c) in enumerate(zip(data, cols)):
        x = i + 1 + rng.uniform(-0.16, 0.16, len(v))
        a.scatter(x, v, s=16 if i == 0 else 26, color=c, alpha=0.75, edgecolor="white", linewidth=0.4, zorder=3)
        med = np.median(v)
        a.hlines(med, i + 1 - 0.36, i + 1 + 0.36, color="black", lw=2, zorder=4)
    if log: a.set_yscale("log")
    a.set_xticks([1, 2]); a.set_xticklabels(["134 mystery\n('neither') stretches", "34 Denisovan-looking\nstretches"])
    a.set_xlim(0.45, 2.55); a.set_ylabel(xlabel); a.set_title(title, loc="left", fontweight="bold")
    if note: a.text(0.02, 0.97, note, transform=a.transAxes, va="top", ha="left", fontsize=9,
                    bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#bbbbbb"))

# A lengths
kb_m = f(t, "length_kb"); kb_d = f(d, "length_kb"); cA = S["comparisons_all_134"]["length_kb"]
two_groups(ax[0, 0], kb_m, kb_d, "Unbroken length (kb)", "A  Unbroken length of the deep stretch",
           note="Median %.1f kb vs %.1f kb\nMann-Whitney p = %.2f; KS p = %.2f\nblack bar = median" % (np.median(kb_m), np.median(kb_d), cA["mannwhitney_p"], cA["ks_p"]))
# B length ages (pyrho)
ag_m = f(t, "length_age_years_pyrho") / 1000; ag_d = f(d, "length_age_years_pyrho") / 1000; cB = S["comparisons_all_134"]["length_age_years_pyrho"]
mb = S["modality"]["length_age_years_pyrho"]
two_groups(ax[0, 1], ag_m, ag_d, "Length-based mixing age (thousand years, pyrho YRI map)", "B  Mixing-wave clock from unbroken length", log=True,
           note="Median %.0f kyr vs %.0f kyr\nMann-Whitney p = %.2f; KS p = %.2f\n1-peak vs 2-peak: $\\Delta$BIC = %.1f (mystery),\n%.1f (Denisovan-looking), %.1f (pooled)\n($\\Delta$BIC > 0 favours 2 peaks)" % (
               np.median(ag_m), np.median(ag_d), cB["mannwhitney_p"], cB["ks_p"], mb["mystery_134"]["delta_bic_1_minus_2"],
               mb["denisovan_looking_34"]["delta_bic_1_minus_2"], mb["pooled_mystery_plus_denisovan_looking"]["delta_bic_1_minus_2"]))
ax[0, 1].axhline(127, color="#555555", ls=":", lw=1)
ax[0, 1].set_ylim(top=ax[0, 1].get_ylim()[1] * 4.0)
ax[0, 1].texts[-1].set_position((0.98, 0.97)); ax[0, 1].texts[-1].set_ha("right")
# C depth
dp_m = f(t, "depth_age_chimpcal_Ma"); dp_d = np.array([T2[r["id"]]["t_blk_ord_cal_Ma"] for r in d]); cC = S["depth_split_from_ordinary_africans_chimpcal_Ma"]["comparison_all_134"]
two_groups(ax[1, 0], dp_m, dp_d, "Split from ordinary Africans (million years, chimp-calibrated)", "C  How deep: split age from ordinary Africans",
           note="Median %.2f Ma vs %.2f Ma\nMann-Whitney p = %.3f; KS p = %.3f\n$\\geq$6 Ma: %d of 134 vs 0 of 34" % (
               np.median(dp_m), np.median(dp_d), cC["mannwhitney_p"], cC["ks_p"], S["depth_split_from_ordinary_africans_chimpcal_Ma"]["n_mystery_ge_6Ma"]))
ax[1, 0].axhline(6, color="#555555", ls=":", lw=1); ax[1, 0].text(0.47, 6.05, "6 Ma", fontsize=8, color="#555555")
# D geography
gm, gd = S["geography_mystery_134"], S["geography_denisovan_looking_34"]
nm_, nd_ = S["nonAfrican_sharing_africa_private_diagnostic_sites"]["mystery_134"], S["nonAfrican_sharing_africa_private_diagnostic_sites"]["denisovan_looking_34"]
labels = ["In all 5\n1000G African\ngroups", "In any of San,\nMbuti, Biaka", "In all 3 of\nSan, Mbuti,\nBiaka", "In San", "In Mbuti", "In Biaka", "$\\geq$2 carriers in\nEuropeans, East\nor South Asians*"]
vm = [gm["present_in_all_5_1KG_AFR_subpops_YRI_ESN_GWD_MSL_LWK"] / gm["n"], gm["present_in_any_hunter_gatherer_group"] / gm["n"],
      gm["present_in_all_3_hunter_gatherer_groups"] / gm["n"], gm["present_by_hunter_gatherer_group"]["San"] / gm["n"],
      gm["present_by_hunter_gatherer_group"]["Mbuti"] / gm["n"], gm["present_by_hunter_gatherer_group"]["Biaka"] / gm["n"],
      nm_["EUR_EAS_SAS_2plus_carriers"] / nm_["n_scoreable_private_diag_ge5"]]
vd = [gd["present_in_all_5_1KG_AFR_subpops_YRI_ESN_GWD_MSL_LWK"] / gd["n"], gd["present_in_any_hunter_gatherer_group"] / gd["n"],
      gd["present_in_all_3_hunter_gatherer_groups"] / gd["n"], gd["present_by_hunter_gatherer_group"]["San"] / gd["n"],
      gd["present_by_hunter_gatherer_group"]["Mbuti"] / gd["n"], gd["present_by_hunter_gatherer_group"]["Biaka"] / gd["n"],
      nd_["EUR_EAS_SAS_2plus_carriers"] / nd_["n_scoreable_private_diag_ge5"]]
cm = [gm["n"]] * 6 + [nm_["n_scoreable_private_diag_ge5"]]; cd = [gd["n"]] * 6 + [nd_["n_scoreable_private_diag_ge5"]]
km = [round(v * n) for v, n in zip(vm, cm)]; kd = [round(v * n) for v, n in zip(vd, cd)]
x = np.arange(len(labels)); w = 0.38
a = ax[1, 1]
b1 = a.bar(x - w / 2, np.array(vm) * 100, w, color=C1, label="134 mystery stretches")
b2 = a.bar(x + w / 2, np.array(vd) * 100, w, color=C2, label="34 Denisovan-looking stretches")
for bb, k, n in zip(b1, km, cm): a.text(bb.get_x() + bb.get_width() / 2, bb.get_height() + 1.5, "%d/%d" % (k, n), ha="center", va="bottom", fontsize=7.5, color=C1)
for bb, k, n in zip(b2, kd, cd): a.text(bb.get_x() + bb.get_width() / 2, bb.get_height() + 1.5, "%d/%d" % (k, n), ha="center", va="bottom", fontsize=7.5, color="#a35f14")
a.set_xticks(x); a.set_xticklabels(labels, fontsize=8.2)
a.set_ylim(0, 128); a.set_yticks([0, 25, 50, 75, 100]); a.set_ylabel("Share of stretches (%)")
a.set_title("D  Where the deep copies are found today", loc="left", fontweight="bold")
a.legend(loc="upper right", bbox_to_anchor=(1.0, 0.99), frameon=False, fontsize=8.5, ncol=1)
a.text(0.0, -0.20, "*Africa-private marker sites only; stretches with fewer than 5 such sites could not be scored (15 mystery, 2 Denisovan-looking).",
       transform=a.transAxes, fontsize=7.8, va="top")
fig.suptitle("134 mystery ('neither') deep African stretches vs 34 Denisovan-looking stretches  —  untested hypothesis", fontsize=13, fontweight="bold")
fig.text(0.5, 0.012, "Data: gnomAD HGDP+1KG phased haplotypes (Koenig et al. 2024; 1000 Genomes 2015; Bergstrom et al. 2020); pyrho YRI map (Spence & Song 2019); "
         "catalog Tier-2 ages (this project). Same length method as the earlier 34-stretch test.", ha="center", fontsize=8, color="#444444")
fig.tight_layout(rect=(0, 0.035, 1, 0.965))
fig.savefig(O + "mystery_134_vs_denisovan_34.png", dpi=150)
print("saved")
