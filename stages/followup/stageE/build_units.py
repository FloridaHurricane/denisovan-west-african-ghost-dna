# Stage E step 2: rebuild shared_all6 (any-haplotype) from the local TRACE ghost tables (overlap/trace_filtered) and attach
# per-bin TRACE confidence (mean posterior, segment length, haplotype count) to the stage B hg19 S units. UNTESTED-HYPOTHESIS WORK.
import pandas as pd, numpy as np, json, gzip, os, sys
from pyliftover import LiftOver
E = "/workspace/ghost-dna/followup/stageE/"; O = "/workspace/ghost-dna/overlap/"
B = 1000
sizes = pd.read_csv(O + "meta/trace_zenodo__data__metadata__hg38.chrom.sizes", sep="\t", header=None, names=["c", "n"]); size = dict(zip(sizes.c, sizes.n))
chroms = ["chr%d" % i for i in range(1, 23)]; nb = {c: size[c] // B + 1 for c in chroms}
pops = {"EUR": "eur", "EAS": "eas", "SAS": "sas", "OCN": "ocn", "LWK": "eafr", "YRI": "wafr"}
cnt = {p: {c: np.zeros(nb[c] + 1) for c in chroms} for p in pops}; spo = {p: {c: np.zeros(nb[c] + 1) for c in chroms} for p in pops}; sln = {p: {c: np.zeros(nb[c] + 1) for c in chroms} for p in pops}
for p, k in pops.items():
    t = pd.read_csv(O + "trace_filtered/trace_t15000_%s.tsv.gz" % k, sep="\t"); g = t[t.assign_label == "Ghost"]
    for c, gg in g.groupby("chromosome"):
        if c not in cnt[p]: continue
        s = gg.start.values // B; e = gg.end.values // B
        for arr, w in ((cnt[p][c], np.ones(len(gg))), (spo[p][c], gg.mean_posterior.values), (sln[p][c], gg["length(bp)"].values.astype(float))):
            np.add.at(arr, s, w); np.add.at(arr, e, -w)
    for c in chroms:
        for d in (cnt, spo, sln): d[p][c] = np.cumsum(d[p][c])[:nb[c]]
bed = pd.read_csv(O + "results/bed_shared_all6_any1hap.bed.gz", sep="\t", header=None, names=["c", "s", "e"])
print("hg38 S segments", len(bed), "bp", int((bed.e - bed.s).sum()))
lo = LiftOver(E + "scratch/hg38ToHg19.over.chain.gz")
sets = json.load(open("/workspace/ghost-dna/followup/stageB/sets_BC_hg19.json")); S = sets["S"]
Sd = {}
for c, s, e in S: Sd.setdefault(c, []).append((s, e))
for c in Sd: Sd[c] = np.array(sorted(Sd[c]))
rows = []
for c, s, e in bed.itertuples(index=False):
    for x in range(s, e, B):
        i = x // B
        a = lo.convert_coordinate(c, x); z = lo.convert_coordinate(c, x + B - 1)
        if not a or not z or a[0][0] != c or z[0][0] != c: continue
        s2, e2 = sorted([a[0][1], z[0][1]]); mid = (s2 + e2) // 2
        arr = Sd.get(c)
        if arr is None: continue
        j = np.searchsorted(arr[:, 0], mid, side="right") - 1
        if j < 0 or mid > arr[j, 1]: continue
        r = dict(chr38=c, bin38=x, chr19=c, s19=s2, e19=e2 + 1, unit_s=int(arr[j, 0]), unit_e=int(arr[j, 1]))
        pp = []; hh = []
        for p in pops:
            n = cnt[p][c][i]; hh.append(n); r["n_" + p] = n
            r["post_" + p] = spo[p][c][i] / n if n > 0 else np.nan; r["len_" + p] = sln[p][c][i] / n if n > 0 else np.nan
        tot = sum(hh); r["n_all"] = tot
        r["post_mean"] = sum(spo[p][c][i] for p in pops) / tot; r["len_mean"] = sum(sln[p][c][i] for p in pops) / tot
        r["post_minpop"] = np.nanmin([r["post_" + p] for p in pops]); r["n_minpop"] = min(hh)
        rows.append(r)
bins = pd.DataFrame(rows); bins.to_csv(E + "results/S_bins_confidence.tsv.gz", sep="\t", index=False)
print("bins", len(bins), "units touched", bins.groupby(["chr19", "unit_s"]).ngroups, "of", len(S))
u = bins.groupby(["chr19", "unit_s", "unit_e"]).agg(nbin=("bin38", "size"), post_mean=("post_mean", "mean"), post_minpop=("post_minpop", "mean"), len_mean=("len_mean", "mean"),
      n_all=("n_all", "mean"), n_minpop=("n_minpop", "mean"), n_YRI=("n_YRI", "mean"), n_LWK=("n_LWK", "mean"), post_YRI=("post_YRI", "mean")).reset_index()
u["bp"] = u.unit_e - u.unit_s
u.to_csv(E + "results/S_units_confidence.tsv", sep="\t", index=False)
print(u.describe().T[["mean", "min", "25%", "50%", "75%", "max"]].round(3))
print("corr:\n", u[["post_mean", "post_minpop", "len_mean", "n_all", "n_minpop", "bp"]].corr().round(2))
