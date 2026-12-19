#!/usr/bin/env python3
"""GD-85: merge Part A results, run stats, write summary.json and chart. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
from scipy import stats
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = "/workspace/ghost-dna/catalog/longread_and_freq_check/"
rows = list(csv.DictReader(open(O + "longread_lengths_34.tsv"), delimiter="\t"))
lt = json.load(open(O + "scratch/labeltransfer.json"))
for r in rows:
    t = lt[r["id"]]
    r["longread_length_kb_same_people_same_labels"] = t["lr_labeltransfer_kb_150"]
    r["longread_labeltransfer_start_hg38"] = t["lr_labeltransfer_start"]; r["longread_labeltransfer_end_hg38"] = t["lr_labeltransfer_end"]
    r["n_shared_samples"] = t["n_shared_samples"]; r["n_deep_haps_longread_transferred"] = t["n_deep_lr"]
    ss = r["shortread_HPRCshared_subset_kb"]
    r["ratio_labeltransfer_over_shortread_subset"] = round(t["lr_labeltransfer_kb_150"] / float(ss), 3) if ss not in ("", "None") else None
    r["ratio_labeltransfer_over_shortread_all"] = round(t["lr_labeltransfer_kb_150"] / float(r["shortread_length_kb"]), 3)
    for k in ("longread_length_kb_150kb_window",): r.pop(k, None)
cols = list(rows[0])
with open(O + "longread_lengths_34.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=cols, delimiter="\t"); wr.writeheader(); wr.writerows(rows)
freq = list(csv.DictReader(open(O + "freq_10_15_regional.tsv"), delimiter="\t"))

def fl(x): return float(x)
def block(sel):
    SR = np.array([fl(r["shortread_length_kb"]) for r in sel]); LR = np.array([fl(r["longread_length_kb_250kb_window"]) for r in sel])
    SS = np.array([fl(r["shortread_HPRCshared_subset_kb"]) for r in sel]); LT = np.array([fl(r["longread_length_kb_same_people_same_labels"]) for r in sel])
    w1 = stats.wilcoxon(LT, SS) if np.any(LT != SS) else None
    return dict(n=len(sel),
        median_shortread_all_people_kb=round(float(np.median(SR)), 2),
        median_longread_carrier_rule_kb=round(float(np.median(LR)), 2),
        median_ratio_longread_carrier_rule_over_shortread=round(float(np.median(LR / SR)), 3),
        median_shortread_same_people_kb=round(float(np.median(SS)), 2),
        median_longread_same_people_same_labels_kb=round(float(np.median(LT)), 2),
        median_ratio_same_people=round(float(np.median(LT / SS)), 3),
        n_identical_same_people=int(np.sum(np.abs(LT - SS) < 0.01)),
        n_longread_longer_same_people=int(np.sum(LT > SS + 0.01)), n_longread_shorter_same_people=int(np.sum(LT < SS - 0.01)),
        n_ratio_ge_1_8_carrier_rule=int(np.sum(LR / SR >= 1.8)), n_ratio_ge_1_8_same_people=int(np.sum(LT / SS >= 1.8)),
        n_longread_ge_110kb_same_people=int(np.sum(LT >= 110)), n_shortread_ge_110kb_all=int(np.sum(SR >= 110)),
        n_longread_within_10pct_same_people=int(np.sum(np.abs(LT / SS - 1) <= 0.10)),
        wilcoxon_same_people_p=round(float(w1.pvalue), 4) if w1 is not None else None,
        loci_ratio_ge_1_5_same_people=[r["locus"] for r, a, b in zip(sel, LT, SS) if a / b >= 1.5])
A = dict(all_34=block(rows), ultra_deep_12=block([r for r in rows if r["ultra_deep_ge34_15"] == "True"]),
         band_8=block([r for r in rows if r["ultra_deep_ge34_15"] == "True" and r["in_10_15pct_band"] == "True"]))
A["loci_with_african_carriers_in_HPRC"] = int(sum(int(r["hprc_afr_carrier_haps"]) > 0 for r in rows))
A["hprc_african_carrier_haps_range"] = [int(min(int(r["hprc_afr_carrier_haps"]) for r in rows)), int(max(int(r["hprc_afr_carrier_haps"]) for r in rows))]
A["carrier_validation_shared_people"] = dict(agree=sum(int(r["carrier_haps_agree"]) for r in rows), longread_only=sum(int(r["carrier_haps_longread_only"]) for r in rows),
                                             shortread_only=sum(int(r["carrier_haps_shortread_only"]) for r in rows))
A["any_censored_at_window_edge"] = any(r["longread_left_censored"] == "True" or r["longread_right_censored"] == "True" for r in rows)
for loc in ("chr10_66426000", "chr3_143410000"):
    r = [x for x in rows if x["locus"] == loc][0]
    A[loc] = {k: r[k] for k in ("shortread_length_kb", "shortread_HPRCshared_subset_kb", "longread_length_kb_250kb_window", "longread_length_kb_same_people_same_labels", "hprc_afr_carrier_haps")}

P5 = ["YRI", "ESN", "GWD", "MSL", "LWK"]
def fblock(sel):
    return dict(n=len(sel),
        all_5_groups_ge5pct=int(sum(int(r["n_of_5_ge5pct"]) == 5 for r in sel)),
        all_5_groups_ge10pct=int(sum(int(r["n_of_5_ge10pct"]) == 5 for r in sel)),
        min_groups_ge5pct=int(min(int(r["n_of_5_ge5pct"]) for r in sel)),
        present_in_all_5=int(sum(fl(r["min_5groups"]) > 0 for r in sel)),
        east_over_west_range=[min(fl(r["east_over_west"]) for r in sel), max(fl(r["east_over_west"]) for r in sel)],
        median_east_over_west=round(float(np.median([fl(r["east_over_west"]) for r in sel])), 2),
        median_max_over_min=round(float(np.median([fl(r["max_over_min"]) for r in sel])), 2),
        top_group_counts={p: int(sum(r["top_group"] == p for r in sel)) for p in P5},
        in_all_3_hunter_gatherer_groups=int(sum(int(r["hunter_gatherer_groups_with_deep_copy"]) == 3 for r in sel)),
        in_at_least_1_hunter_gatherer_group=int(sum(int(r["hunter_gatherer_groups_with_deep_copy"]) >= 1 for r in sel)))
Bf = dict(target_8=fblock([r for r in freq if r["target_8"] == "True"]), ultra_deep_12=fblock([r for r in freq if r["ultra_deep_ge34_15"] == "True"]))
Bf["target_8_table"] = [{k: r[k] for k in ["locus", "genes", "d_blk_ord", "catalog_f_blk_afr"] + ["freq_" + p for p in P5 + ["San", "Mbuti", "Biaka"]] + ["min_5groups", "max_5groups", "n_of_5_ge5pct", "n_of_5_ge10pct", "west_freq_YRI_ESN_GWD_MSL", "east_freq_LWK", "east_over_west"]} for r in freq if r["target_8"] == "True"]
logged = sum(int(l.split("\t")[0]) for l in open(O + "bytes_downloaded.log"))
summ = dict(status="Untested hypothesis - open data only", task="GD-85 long-read length and regional spread checks",
    partA=A, partB=Bf,
    downloads=dict(logged_bytes=logged, logged_MB=round(logged / 1e6, 2),
                   note="Includes 67.3 MB wasted by a runaway fetch on chr18:77,966,000 (window ran to the chromosome end; fixed and refetched) and repeat fetches of the file header. Plus ~4.9 MB of small header probes before logging started. Total well under the 500 MB cap.",
                   estimated_total_MB_including_probes=round(logged / 1e6 + 4.9, 1)),
    sources=dict(longread="HPRC Release 2, Minigraph-Cactus v2.1 GRCh38 phased VCF (pgbi), AWS Open Data: https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/hprc-v2.1-mc-grch38.pgbi.vcf.gz",
                 shortread="gnomAD HGDP + 1000 Genomes phased haplotypes (hg38), local windows from catalog/denisovan_origin; lengths from catalog/traits_and_two_waves/two_waves_lengths_34.tsv",
                 regional="catalog/denisovan_origin/denisovan_origin_step3_step4.tsv (freq_deep per group); catalog trace-zenodo/catalog203.tsv"))
json.dump(summ, open(O + "summary.json", "w"), indent=1)
print(json.dumps(A, indent=1)); print(json.dumps({k: v for k, v in Bf.items()}, indent=1))

# ---------------- chart ----------------
fig = plt.figure(figsize=(15, 13))
gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.42, wspace=0.25)
ax = fig.add_subplot(gs[0, :])
order = sorted(rows, key=lambda r: fl(r["shortread_length_kb"]))
y = np.arange(len(order))
sr = [fl(r["shortread_length_kb"]) for r in order]; ss = [fl(r["shortread_HPRCshared_subset_kb"]) for r in order]; lt_ = [fl(r["longread_length_kb_same_people_same_labels"]) for r in order]
for i in range(len(order)):
    ax.plot([ss[i], lt_[i]], [y[i], y[i]], color="#bbbbbb", lw=1.5, zorder=1)
ax.scatter(sr, y, marker="s", s=45, color="#444444", label="Short-read, all people (published, median 59.8 kb)", zorder=3)
ax.scatter(ss, y, marker="o", s=55, facecolor="white", edgecolor="#1f77b4", lw=1.8, label="Short-read, same people as long-read panel", zorder=3)
ax.scatter(lt_, y, marker="D", s=50, color="#d62728", label="Long-read (HPRC R2), same people, same labels", zorder=4)
labs = []
for r in order:
    tag = r["locus"].replace("_", " ")
    if r["locus"] == "chr10_66426000": tag += " (Block D)"
    if r["locus"] == "chr3_143410000": tag += " (SLC9A9)"
    if r["ultra_deep_ge34_15"] == "True": tag = "* " + tag
    labs.append(tag)
ax.set_yticks(y); ax.set_yticklabels(labs, fontsize=8.5)
for tick, r in zip(ax.get_yticklabels(), order):
    if r["ultra_deep_ge34_15"] == "True": tick.set_fontweight("bold")
ax.axvline(120, color="green", ls="--", lw=1); ax.text(121, len(order) - 0.3, "120 kb", color="green", fontsize=9)
ax.axvline(60, color="gray", ls=":", lw=1); ax.text(61, len(order) - 0.3, "60 kb", color="gray", fontsize=9)
ax.set_xlabel("Unbroken stretch length (kb)"); ax.set_xlim(0, 215)
ax.set_title("A. Stretch length: short-read vs long-read phased African copies (* bold = 12 ultra-deep stretches)", fontsize=12)
ax.legend(loc="lower right", fontsize=9, framealpha=0.95)
ax.grid(axis="x", alpha=0.3)

ax2 = fig.add_subplot(gs[1, 0])
ax2.scatter(ss, lt_, s=60, c=["#d62728" if r["ultra_deep_ge34_15"] == "True" else "#1f77b4" for r in order], zorder=3)
mx = max(max(ss), max(lt_)) * 1.08
ax2.plot([0, mx], [0, mx], "k-", lw=1, label="same length"); ax2.plot([0, mx / 2], [0, mx], "g--", lw=1, label="long-read = 2x short-read")
for r, a, b in zip(order, ss, lt_):
    if r["locus"] in ("chr10_66426000", "chr3_143410000", "chr3_66890000"):
        ax2.annotate({"chr10_66426000": "Block D", "chr3_143410000": "SLC9A9", "chr3_66890000": "chr3 66.89M"}[r["locus"]], (a, b), xytext=(5, -10), textcoords="offset points", fontsize=8.5)
ax2.set_xlim(0, mx); ax2.set_ylim(0, mx)
ax2.set_xlabel("Short-read length, same people (kb)"); ax2.set_ylabel("Long-read length, same people (kb)")
ax2.set_title("A. Paired comparison (red = ultra-deep)", fontsize=11); ax2.legend(loc="upper left", fontsize=9); ax2.grid(alpha=0.3)

ax3 = fig.add_subplot(gs[1, 1])
f12 = sorted([r for r in freq if r["ultra_deep_ge34_15"] == "True"], key=lambda r: (r["target_8"] != "True", -fl(r["d_blk_ord"])))
cols_ = P5 + ["San", "Mbuti", "Biaka"]
Mx = np.array([[fl(r["freq_" + p]) * 100 for p in cols_] for r in f12])
im = ax3.imshow(Mx, cmap="YlOrRd", aspect="auto", vmin=0, vmax=max(30, Mx.max()))
for i in range(Mx.shape[0]):
    for j in range(Mx.shape[1]):
        ax3.text(j, i, "%.1f" % Mx[i, j], ha="center", va="center", fontsize=8, color="black" if Mx[i, j] < 25 else "white")
ax3.set_xticks(range(len(cols_))); ax3.set_xticklabels(["YRI\n(W)", "ESN\n(W)", "GWD\n(W)", "MSL\n(W)", "LWK\n(E)", "San\n(HG)", "Mbuti\n(HG)", "Biaka\n(HG)"], fontsize=8.5)
ax3.set_yticks(range(len(f12)))
ax3.set_yticklabels([(("8-band: " if r["target_8"] == "True" else "other: ") + r["locus"].replace("_", " ") + (" Block D" if r["locus"] == "chr10_66426000" else "") + (" SLC9A9" if r["locus"] == "chr3_143410000" else "")) for r in f12], fontsize=8.5)
ax3.axhline(7.5, color="black", lw=1.5)
ax3.set_title("B. Deep-copy frequency (%) in African groups\n12 ultra-deep stretches; top 8 = the 10-15% band", fontsize=11)
cb = fig.colorbar(im, ax=ax3, fraction=0.04, pad=0.02); cb.set_label("% of haplotypes", fontsize=9)
ax.set_ylim(-0.8, len(order) - 0.2)
fig.suptitle("Long-read stretch lengths and regional spread of Denisovan-looking stretches\nUntested hypothesis - open data only", fontsize=14, y=0.985)
fig.savefig(O + "longread_and_regional_check.png", dpi=130, bbox_inches="tight")
print("chart saved")
