import json, csv
Y = "/workspace/ghost-dna/followup/stageY/"
S = json.load(open(Y + "results/stageY_scan_clusters.json")); loci = {l["name"]: l for l in json.load(open(Y + "results/loci.json"))}; DC = json.load(open(Y + "results/stageY_D_class_metrics.json"))
def kind(cl):
    pan = cl["PanAfrican"][0] / cl["PanAfrican"][1]; ooa = cl["OutOfAfrica"][0] / cl["OutOfAfrica"][1]
    if pan >= 0.01 and ooa <= 0.002: return "African-only"
    if pan <= 0.002 and ooa >= 0.005: return "non-African (Papuan/Asian-enriched)"
    return "shared"
rows = []; summ = dict(African_only=0, non_African=0, shared=0, n_loci=0)
def hg19(nm):
    l = loci.get(nm); return "chr%s:%.2f Mb" % (l["ch"], l["wins"][0][3] / 1e6) if l else "chr10:66.44 Mb"
for nm, v in S.items():
    if nm == "chr10_D": continue
    cands = [c for c in v["clusters"] if c["ratio"] >= 2.0 and c["n"] <= 700]
    if not cands: cands = v["clusters"][:1]
    top = cands[0]; k = kind(top); summ["n_loci"] += 1; summ["African_only" if k == "African-only" else ("non_African" if k.startswith("non") else "shared")] += 1
    afr_best = next((c for c in cands if kind(c) == "African-only"), None)
    nonafr = [c for c in cands if kind(c).startswith("non") and c is not top]
    summ.setdefault("loci_with_African_only_block", 0); summ.setdefault("loci_with_nonAfrican_block", 0)
    summ["loci_with_African_only_block"] += int(any(kind(c) == "African-only" for c in cands)); summ["loci_with_nonAfrican_block"] += int(any(kind(c).startswith("non") for c in cands))
    for tag, c in (("top", top), ("best African-only", afr_best if (afr_best and afr_best is not top) else None), ("also: non-African block", nonafr[0] if nonafr else None)):
        if c is None: continue
        rows.append(dict(locus_hg19=hg19(nm), window=nm, which=tag, type=kind(c), n_copies=c["n"], times_more_different_than_ordinary=round(c["ratio"], 2), diff_per_kb_vs_ordinary=round(c["d_between_per_kb"], 2), Pan_African_pct=round(100 * c["PanAfrican"][0] / c["PanAfrican"][1], 2), OutOfAfrica_EUR_EAS_SAS_pct=round(100 * sum(c[x][0] for x in ("EUR", "EAS", "SAS")) / (c["EUR"][1] + c["EAS"][1] + c["SAS"][1]), 2), Papuan_pct=round(100 * c["Papuan"][0] / c["Papuan"][1], 1), Bougainville_pct=round(100 * c["Bougainville"][0] / c["Bougainville"][1], 1), MiddleEast_pct=round(100 * c["MiddleEast"][0] / c["MiddleEast"][1], 1), tract_kb=round(c.get("tract_kb", 0), 1), tract_cut_off_by_window=c.get("touches_window_edge", None), window_kb=round(v["window_kb"], 1)))
rows.append(dict(locus_hg19="chr10:66.44 Mb (D)", window="chr10_D", which="D class (n=223 of 6,754 copies)", type="African-only (+Middle East 11)", n_copies=DC["n_D"], times_more_different_than_ordinary=round(DC["tract_distance_per_kb"]["D_vs_ordinaryAfrican"] / DC["tract_distance_per_kb"]["ordAfr_vs_ordAfr"], 2), diff_per_kb_vs_ordinary=round(DC["tract_distance_per_kb"]["D_vs_ordinaryAfrican"], 2), Pan_African_pct=round(100 * DC["D_PanAfrican"][0] / DC["D_PanAfrican"][1], 2), OutOfAfrica_EUR_EAS_SAS_pct=0.0, Papuan_pct=0.0, Bougainville_pct=0.0, MiddleEast_pct=round(100 * 11 / 312, 1), tract_kb=34.3, tract_cut_off_by_window=False, window_kb=80.0))
with open(Y + "results/stageY_scan_table.tsv", "w") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); [w.writerow(r) for r in rows]
json.dump(summ, open(Y + "results/stageY_scan_summary.json", "w")); print(summ)
for r in rows: print(r["locus_hg19"], "|", r["which"], "|", r["type"], "| n", r["n_copies"], "x%.1f" % r["times_more_different_than_ordinary"], "| Pan %.1f%% OOA %.2f%% Pap %.0f%% Boug %.0f%% ME %.1f%% | tract %.1f%s" % (r["Pan_African_pct"], r["OutOfAfrica_EUR_EAS_SAS_pct"], r["Papuan_pct"], r["Bougainville_pct"], r["MiddleEast_pct"], r["tract_kb"], "+" if r["tract_cut_off_by_window"] else ""))
