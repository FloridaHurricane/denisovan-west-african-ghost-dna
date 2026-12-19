#!/usr/bin/env python3
"""Summarize GD-80 Path 1 GC Showdown (No / Quarter / Half / Full GC) head-to-head against
Path 2 (followup6/results/gc_sensitivity_summary.json) and the real verified 1000G African catalog.
Produces:
  - path1_vs_path2_summary.json
  - path1_vs_path2_gc_showdown.png
UNTESTED HYPOTHESIS WORK."""

import os, sys, json
sys.dont_write_bytecode = True
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

F5 = "/workspace/ghost-dna/catalog/followup5/"
F6 = "/workspace/ghost-dna/catalog/followup6/"
OUT = "/workspace/ghost-dna/catalog/path1_gc_showdown/"
RES = OUT + "results/"
NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 120

# Load summarize5 & strict mask identically to followup6/summarize_gc.py
src = open(F5 + "summarize5.py").read()
s5 = type(sys)("s5")
exec(src[:src.index("out = {}")], s5.__dict__)

S = np.load(F5 + "maps/strict_mask_hg38_intervals.npz")
def cumfun(ch):
    iv = S[ch]; s = iv[:, 0].astype(np.int64); e = iv[:, 1].astype(np.int64)
    cs = np.concatenate([[0], np.cumsum(e - s)])
    def cum(x):
        i = np.searchsorted(s, x, side="right"); out = cs[i].copy(); j = i - 1; m = j >= 0
        out[m] -= np.maximum(0, e[j[m]] - x[m]); return out
    return cum
CUM = {ch: cumfun(ch) for ch in S.files}

def strict_flags(rep):
    W = np.array([x["w"] for x in rep["windows"]], dtype=np.int64)
    if not len(W): return {}
    A = rep["start"] + W * 17000
    sc = CUM[rep["chr"]](A + 34000) - CUM[rep["chr"]](A)
    return {int(w): bool(c >= 12000) for w, c in zip(W, sc)}

def prep(rep):
    ok = strict_flags(rep); ws = []
    for x in rep["windows"]:
        if "M" not in x or not ok.get(x["w"], False): continue
        y = x["M"]
        if not y["simrule"]: continue
        ws.append({"w": x["w"], "rate": x.get("rate"), "M": dict(y, type=y["type_cat"])})
    return dict(rep, windows=ws)

def dbo_stats(reps):
    vals = []; nominal = 0
    for r in reps:
        nominal += 5000000 // 17000 - 1
        ok = strict_flags(r)
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if y["simrule"]: vals.append(y["dbo10"])
    v = np.asarray(vals, float)
    d = {"n": int(len(v))}
    for q in (50, 90, 95, 99): d["p%d" % q] = round(float(np.percentile(v, q)), 2)
    d["max"] = round(float(v.max()), 2)
    d["frac_ge20"] = round(float((v >= 20).mean()), 4)
    d["frac_ge28"] = round(float((v >= 28.0).mean()), 5)
    d["frac_ge34.15"] = round(float((v >= 34.15).mean()), 5)
    d["counted_fraction_of_nominal"] = round(len(v) / nominal, 4)
    return d

def ge28_summary(reps):
    """Also compute stratum-reweighted per-genome clusters at dbo10 >= 28.0 (prompt check)."""
    DEN = ("Den", "DenLean")
    rc = []
    for r in reps:
        ok = strict_flags(r)
        ao28 = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 28.0:
                ao28.append((x["w"], y))
        all_c = s5.clusters([w for w, _ in ao28])
        den_c = s5.clusters([w for w, y in ao28 if y["type_cat"] in DEN])
        rc.append((r["stratum"], all_c, den_c))
    out = {}
    for idx, name in [(1, "ge28_all"), (2, "ge28_den")]:
        tot = 0.0; var = 0.0
        for st in s5.sizes:
            vals = np.array([row[idx] for row in rc if row[0] == st], float)
            if len(vals) == 0: continue
            tot += s5.gshare[st] * vals.mean()
            if len(vals) > 1: var += s5.gshare[st] ** 2 * vals.var(ddof=1) / len(vals)
        out[name] = round(tot * s5.SCALE, 2)
        out[name + "_se"] = round(np.sqrt(var) * s5.SCALE, 2)
    return out

def tract_summary(reps):
    """Deduplicate overlapping 34-kb hit windows into clusters (gap > 2 windows = new cluster)
    and collect the peak-dbo10 window's unbroken tract length & pyrho_yri length-age per cluster."""
    DEN = ("Den", "DenLean")
    lengths_kb = []; cms = []; ages_yr = []; n_markers = []
    for r in reps:
        ok = strict_flags(r)
        hits = []
        for x in r["windows"]:
            if "M" not in x or not ok.get(x["w"], False): continue
            y = x["M"]
            if y["simrule"] and y["f_ooa"] <= 0.015 and y["dbo10"] >= 34.15 and y["type_cat"] in DEN and "tract" in y:
                hits.append((x["w"], y))
        if not hits: continue
        hits.sort(key=lambda t: t[0])
        # Group into clusters (same gap > 2 rule as s5.clusters)
        cl = [[hits[0]]]
        for h in hits[1:]:
            if h[0] - cl[-1][-1][0] > 2:
                cl.append([h])
            else:
                cl[-1].append(h)
        for group in cl:
            best = max(group, key=lambda t: t[1]["dbo10"])[1]["tract"]
            lengths_kb.append(best["length_kb"])
            cms.append(best["pyrho_cM"])
            n_markers.append(best["n_markers"])
            if best["length_age_yr"] is not None:
                ages_yr.append(best["length_age_yr"])
    if not lengths_kb:
        return {"n_clusters": 0}
    L_arr = np.array(lengths_kb); A_arr = np.array(ages_yr) if ages_yr else np.array([])
    return {
        "n_clusters": len(lengths_kb),
        "length_kb_median": round(float(np.median(L_arr)), 1),
        "length_kb_iqr": [round(float(np.percentile(L_arr, 25)), 1), round(float(np.percentile(L_arr, 75)), 1)],
        "length_kb_range": [round(float(L_arr.min()), 1), round(float(L_arr.max()), 1)],
        "pyrho_cM_median": round(float(np.median(cms)), 5),
        "length_age_yr_median": round(float(np.median(A_arr)), 0) if len(A_arr) else None,
        "length_age_yr_iqr": [round(float(np.percentile(A_arr, 25)), 0), round(float(np.percentile(A_arr, 75)), 0)] if len(A_arr) else None,
        "n_markers_median": round(float(np.median(n_markers)), 1),
    }

# Load Path 2 + Real from followup6
p2_full = json.load(open(F6 + "results/gc_sensitivity_summary.json"))

LEVELS = [
    ("nogc", "No GC (0)", 0.0),
    ("gcquarter", "Quarter GC (1.5e-8)", 1.5e-8),
    ("gchalf", "Half GC (3.0e-8)", 3.0e-8),
    ("gcfull", "Full GC (5.9e-8)", 5.9e-8),
]

path1_runs = {}
for tag, short_label, gc_rate in LEVELS:
    fn = RES + f"rescore_pyrho_yri_{tag}_path1_{NREP}.json"
    D = json.load(open(fn))
    model = list(D)[0]
    v = D[model]
    s = s5.summarize([prep(r) for r in v["reps"]], "M")
    path1_runs[tag] = {
        "label": v["label"],
        "short_label": short_label,
        "gc_rate": gc_rate,
        "gc": v["gc"],
        "n_reps": v["n_reps"],
        "Mb_simulated": v["n_reps"] * 5,
        "elapsed_sec": v.get("elapsed_sec"),
        "params": v.get("params"),
        "masked_archaic_plus_strict|blockrule_sim|catalog_metric": s,
        "ge28_summary": ge28_summary(v["reps"]),
        "dbo10_M_strict_simrule": dbo_stats(v["reps"]),
        "tract_lengths_ge34.15_den": tract_summary(v["reps"]),
    }

# Assemble comparison table
def extract_p2(key):
    r = p2_full["runs"][key]
    s = r["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]
    e = s["per_genome_2.8Gb_reweighted"]
    se = s["per_genome_se"]
    return {
        "label": r["label"], "n_reps": r["n_reps"], "gc": r["gc"],
        "deep_all": e["deep_all"], "deep_den": e["deep_den"], "deep_neither": e["deep_neither"],
        "ge_all": e["ge_all"], "ge_all_se": se["ge_all"],
        "ge_den": e["ge_den"], "ge_den_se": se["ge_den"],
        "ge_den_f1015": e["ge_den_f1015"], "ge_den_f1015_se": se["ge_den_f1015"],
        "max_dbo10_africa_only": s["max_dbo10_africa_only"],
    }

path2_comp = {
    "ragsdale_nogc": extract_p2("pyrho_yri_ragsdale_merger_with_stem_migration"),
    "ragsdale_gcquarter": extract_p2("pyrho_yri_gcquarter_ragsdale_merger_with_stem_migration"),
    "ragsdale_gchalf": extract_p2("pyrho_yri_gchalf_ragsdale_merger_with_stem_migration"),
    "ragsdale_gcfull": extract_p2("pyrho_yri_gc_ragsdale_merger_with_stem_migration"),
    "cousins_nogc": extract_p2("pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20"),
    "cousins_gcfull": extract_p2("pyrho_yri_gcfull_cousins2025_structured_split1.5Ma_merge290ka_80_20"),
}

summary = {
    "note": "UNTESTED HYPOTHESIS WORK. Head-to-head Path 1 (Super-Archaic Ghost 2.75 Ma, 5% AFR at 127 ka, 5% DEN at 350 ka) vs Path 2 (African Stem: Ragsdale 2023 & Cousins 2025) under pyrho_yri recombination map, archaic+strict mask, sim block rule, catalog metric, 100 bp GC tract. Counts per genome (2.8 Gb, stratum-reweighted).",
    "real_1000G_AFR": {
        "verified_catalog": p2_full["real_1000G_AFR"]["verified_catalog"],
        "genomewide_dense_baseline_ge34.15_all": 530.7,
        "real_34_stretches_length_kb_median": 59.8,
        "real_34_stretches_length_kb_range": [16.7, 139.3],
        "real_34_stretches_length_age_yr_median": 127000,
    },
    "path1_superarchaic_ghost": path1_runs,
    "path2_african_stem_followup6": path2_comp,
}

with open(OUT + "path1_vs_path2_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)

# Print clean summary table
print("\n=== HEAD-TO-HEAD SUMMARY (Per 2.8 Gb Genome, Stratum-Reweighted) ===")
print(f"{'Model / GC level':48s} | {'ge_den':>10s} | {'f1015':>10s} | {'ge_all':>9s} | {'max_dbo':>7s} | {'tract_kb (age)'}")
print("-" * 112)
print(f"{'REAL Verified 1000G African Catalog':48s} | {'12.00':>10s} | {'8.00':>10s} | {'93 (531*)':>9s} | {'~45+':>7s} | 59.8 kb (~127 ka)")
for tag, short_label, _ in LEVELS:
    r = path1_runs[tag]
    s = r["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]
    e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]
    tr = r["tract_lengths_ge34.15_den"]
    tr_str = f"{tr['length_kb_median']} kb (~{int(tr['length_age_yr_median']/1000)} ka, n={tr['n_clusters']})" if tr.get("n_clusters") and tr.get("length_age_yr_median") else f"n={tr.get('n_clusters',0)}"
    print(f"{'Path 1 Ghost 2.75Ma - ' + short_label:48s} | {e['ge_den']:5.2f}±{se['ge_den']:4.2f} | {e['ge_den_f1015']:5.2f}±{se['ge_den_f1015']:4.2f} | {e['ge_all']:9.1f} | {s['max_dbo10_africa_only']:7.1f} | {tr_str}")
print("-" * 112)
for k in ["ragsdale_nogc", "ragsdale_gcquarter", "ragsdale_gchalf", "ragsdale_gcfull", "cousins_nogc", "cousins_gcfull"]:
    p = path2_comp[k]
    print(f"{'Path 2 ' + p['label']:48s} | {p['ge_den']:5.2f}±{p['ge_den_se']:4.2f} | {p['ge_den_f1015']:5.2f}±{p['ge_den_f1015_se']:4.2f} | {p['ge_all']:9.1f} | {p['max_dbo10_africa_only']:7.1f} | -")

# === Publication-style head-to-head chart ===
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8), dpi=200)
fig.patch.set_facecolor("white")

x_gc = np.array([0.0, 1.5, 3.0, 5.9])
x_labels = ["No GC\n(0)", "Quarter\n(1.5e-8)", "Half\n(3.0e-8)", "Full\n(5.9e-8)"]

p1_den = [path1_runs[t]["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]["per_genome_2.8Gb_reweighted"]["ge_den"] for t, _, _ in LEVELS]
p1_den_se = [path1_runs[t]["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]["per_genome_se"]["ge_den"] for t, _, _ in LEVELS]

p1_f = [path1_runs[t]["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]["per_genome_2.8Gb_reweighted"]["ge_den_f1015"] for t, _, _ in LEVELS]
p1_f_se = [path1_runs[t]["masked_archaic_plus_strict|blockrule_sim|catalog_metric"]["per_genome_se"]["ge_den_f1015"] for t, _, _ in LEVELS]

p2_rag_keys = ["ragsdale_nogc", "ragsdale_gcquarter", "ragsdale_gchalf", "ragsdale_gcfull"]
p2_rag_den = [path2_comp[k]["ge_den"] for k in p2_rag_keys]
p2_rag_den_se = [path2_comp[k]["ge_den_se"] for k in p2_rag_keys]
p2_rag_f = [path2_comp[k]["ge_den_f1015"] for k in p2_rag_keys]
p2_rag_f_se = [path2_comp[k]["ge_den_f1015_se"] for k in p2_rag_keys]

p2_c_x = np.array([0.0, 5.9])
p2_c_den = [path2_comp["cousins_nogc"]["ge_den"], path2_comp["cousins_gcfull"]["ge_den"]]
p2_c_den_se = [path2_comp["cousins_nogc"]["ge_den_se"], path2_comp["cousins_gcfull"]["ge_den_se"]]
p2_c_f = [path2_comp["cousins_nogc"]["ge_den_f1015"], path2_comp["cousins_gcfull"]["ge_den_f1015"]]
p2_c_f_se = [path2_comp["cousins_nogc"]["ge_den_f1015_se"], path2_comp["cousins_gcfull"]["ge_den_f1015_se"]]

c_p1 = "#1b7837"      # deep green
c_rag = "#d95f02"     # orange
c_cou = "#7570b3"     # purple
c_real = "#b2182b"    # crimson

# Panel A: All ultra-deep (>=34.15) Denisovan-looking stretches per genome
ax1.axhline(12.0, color=c_real, linestyle="--", linewidth=1.8, zorder=2, label="Real verified catalog (12 in A; 8 in B)")
ax1.errorbar(x_gc, p1_den, yerr=p1_den_se, fmt="-o", color=c_p1, linewidth=2.4, markersize=7, capsize=4, zorder=4,
             label="Path 1: Super-Archaic Ghost (2.75 Ma, 5% AFR / 5% DEN)")
ax1.errorbar(x_gc, p2_rag_den, yerr=p2_rag_den_se, fmt="-s", color=c_rag, linewidth=2.2, markersize=6.5, capsize=4, zorder=3,
             label="Path 2: Ragsdale 2023 African Stem (1.5 Ma)")
ax1.errorbar(p2_c_x, p2_c_den, yerr=p2_c_den_se, fmt="--^", color=c_cou, linewidth=2.0, markersize=7, capsize=4, zorder=3,
             label="Path 2: Cousins 2025 African Stem (1.5 Ma)")

for xi, yi, sei in zip(x_gc, p1_den, p1_den_se):
    ax1.annotate(f"{yi:.1f}", (xi, yi + sei), textcoords="offset points", xytext=(0, 7),
                 ha="center", fontsize=9.5, fontweight="bold", color=c_p1)

rag_offsets_a = [(0, 14), (0, 10), (0, 12), (0, 14)]
for (xi, yi, sei), (ox, oy) in zip(zip(x_gc, p2_rag_den, p2_rag_den_se), rag_offsets_a):
    ax1.annotate(f"{yi:.2f}", (xi, max(yi + sei, 12.0 if xi in (0.0, 5.9) else yi + sei)),
                 textcoords="offset points", xytext=(ox, oy),
                 ha="center", fontsize=8.8, fontweight="bold", color=c_rag)
ax1.annotate("Cousins: 0.00", (5.9, 0.0), textcoords="offset points", xytext=(-36, -13),
             ha="center", fontsize=8.3, fontweight="bold", color=c_cou)

ax1.set_xticks(x_gc)
ax1.set_xticklabels(x_labels)
ax1.set_xlim(-0.6, 6.6)
ax1.set_ylim(-18, 228)
ax1.set_ylabel("Ultra-deep Denisovan-looking stretches per genome\n(Africa-only, d_blk_ord >= 34.15 per 10 kb)", fontsize=10)
ax1.set_xlabel("Short-patch DNA-copying (gene conversion) rate, 100 bp tract", fontsize=10)
ax1.set_title("A. Ultra-Deep Denisovan-Looking Stretches", fontsize=11.5, fontweight="bold", pad=10)
ax1.grid(axis="y", linestyle=":", alpha=0.45)

# Panel B: At Block D's 10-15% African frequency (f1015)
ax2.axhline(8.0, color=c_real, linestyle="--", linewidth=1.8, zorder=2)
ax2.errorbar(x_gc, p1_f, yerr=p1_f_se, fmt="-o", color=c_p1, linewidth=2.4, markersize=7, capsize=4, zorder=4)
ax2.errorbar(x_gc, p2_rag_f, yerr=p2_rag_f_se, fmt="-s", color=c_rag, linewidth=2.2, markersize=6.5, capsize=4, zorder=3)
ax2.errorbar(p2_c_x, p2_c_f, yerr=p2_c_f_se, fmt="--^", color=c_cou, linewidth=2.0, markersize=7, capsize=4, zorder=3)

for xi, yi, sei in zip(x_gc, p1_f, p1_f_se):
    ax2.annotate(f"{yi:.1f}", (xi, yi + sei), textcoords="offset points", xytext=(0, 7),
                 ha="center", fontsize=9.5, fontweight="bold", color=c_p1)

rag_offsets_b = [(0, -14), (0, -14), (0, 8), (0, 8)]
for (xi, yi, sei), (ox, oy) in zip(zip(x_gc, p2_rag_f, p2_rag_f_se), rag_offsets_b):
    y_anchor = (yi - sei) if oy < 0 else (yi + sei)
    ax2.annotate(f"{yi:.2f}", (xi, y_anchor), textcoords="offset points", xytext=(ox, oy),
                 ha="center", fontsize=8.8, fontweight="bold", color=c_rag)
ax2.annotate("Cousins: 0.00", (5.9, 0.0), textcoords="offset points", xytext=(-36, -13),
             ha="center", fontsize=8.3, fontweight="bold", color=c_cou)

ax2.set_xticks(x_gc)
ax2.set_xticklabels(x_labels)
ax2.set_xlim(-0.6, 6.6)
ax2.set_ylim(-6.5, 64)
ax2.set_ylabel("Ultra-deep Denisovan-looking stretches at 10–15% AFR freq\n(Block D's frequency band, per 2.8 Gb genome)", fontsize=10)
ax2.set_xlabel("Short-patch DNA-copying (gene conversion) rate, 100 bp tract", fontsize=10)
ax2.set_title("B. At Block D's 10–15% Frequency Band", fontsize=11.5, fontweight="bold", pad=10)
ax2.grid(axis="y", linestyle=":", alpha=0.45)

handles, labels = ax1.get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=2, frameon=True, facecolor="#f8f9fa", edgecolor="#cccccc", fontsize=9.5, bbox_to_anchor=(0.5, 0.01))
fig.suptitle("Path 1 (Super-Archaic Ghost) vs. Path 2 (African Stem) Under Short-Patch DNA-Copying\n(Untested Hypothesis | pyrho_yri Map | Strict + Archaic Mask | Error Bars = ±1 SE)",
             fontsize=12.5, fontweight="bold", y=0.98)
plt.tight_layout(rect=[0.0, 0.12, 1.0, 0.91])
plt.savefig(OUT + "path1_vs_path2_gc_showdown.png", dpi=200)
print("\nSaved chart to", OUT + "path1_vs_path2_gc_showdown.png")
