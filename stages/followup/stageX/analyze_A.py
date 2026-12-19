# Stage X part A analysis (UNTESTED-HYPOTHESIS WORK): homozygous-D vs non-carrier read depth, alignment quality, allele balance at hg38 chr10:64,664,651-64,698,911.
import json, os, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind
X = "/workspace/ghost-dna/followup/stageX/"; R0, T0, T1 = 64564651, 64664651, 64698911
plan = pd.read_csv(X + "results/stageW_30x_sample_plan.tsv", sep="\t"); plan = plan[[os.path.exists(X + "results/per_sample/%s.npz" % s) for s in plan["sample"]]].reset_index(drop=True)
Z = {s: np.load(X + "results/per_sample/%s.npz" % s) for s in plan["sample"]}; AB = {s: json.load(open(X + "results/per_sample/%s_ab.json" % s)) for s in plan["sample"]}
nb = len(Z[plan["sample"][0]]["D_all"]); b0 = -(-(T0 - R0) // 1000); b1 = (T1 + 1 - R0) // 1000 - 1  # bins fully inside tract
tr = np.zeros(nb, bool); tr[b0:b1 + 1] = True; fl = np.ones(nb, bool); fl[max(0, b0 - 10):b1 + 11] = False  # flank bins >= 10 kb from tract
grp = np.array(plan["group"]); g1 = grp == "homD"; g0 = grp == "noD"
out = dict(note="homD = homozygous haplotype-D carriers (Stage V definition); noD = non-carriers; YRI/LWK; NYGC 30x GRCh38 CRAM slices.", n=dict(homD=int(g1.sum()), noD=int(g0.sum())), samples=dict(zip(plan["sample"], plan["group"])), tract_bins=[int(b0), int(b1)], n_tract_bins=int(tr.sum()), n_flank_bins=int(fl.sum()))
def cmp(v, label):
    v = np.array(v, float); a, b = v[g1], v[g0]
    d = dict(homD_mean=float(a.mean()), homD_sd=float(a.std(ddof=1)), noD_mean=float(b.mean()), noD_sd=float(b.std(ddof=1)), homD_min=float(a.min()), homD_max=float(a.max()), noD_min=float(b.min()), noD_max=float(b.max()), MW_p=float(mannwhitneyu(a, b).pvalue), diff=float(a.mean() - b.mean()))
    rng = np.random.default_rng(1); bs = [rng.choice(a, len(a)).mean() - rng.choice(b, len(b)).mean() for _ in range(4000)]; d["diff_ci"] = np.percentile(bs, [2.5, 97.5]).tolist(); return d
# ---- depth
D = {}
for k in ("all", "mq20", "mq0"):
    A = np.array([Z[s]["D_" + k] for s in plan["sample"]]); D[k] = A
ratio = {k: np.array([D[k][i][tr].mean() / D[k][i][fl].mean() for i in range(len(plan))]) for k in ("all", "mq20")}
out["depth"] = dict(mean_flank_depth_by_sample={s: float(D["all"][i][fl].mean()) for i, s in enumerate(plan["sample"])}, ratio_all=cmp(ratio["all"], "r"), ratio_mq20=cmp(ratio["mq20"], "r"), per_sample_ratio=dict(zip(plan["sample"], np.round(ratio["all"], 3).tolist())),
                    mq0_depth_tract=cmp([D["mq0"][i][tr].mean() for i in range(len(plan))], "m"), mean_depth_tract=cmp([D["all"][i][tr].mean() for i in range(len(plan))], "d"), mean_depth_flank=cmp([D["all"][i][fl].mean() for i in range(len(plan))], "d"))
N = np.array([D["all"][i] / D["all"][i][fl].mean() for i in range(len(plan))])  # per-sample normalised profile
tt = [ttest_ind(N[g1][:, j], N[g0][:, j], equal_var=False) for j in range(nb)]
tstat = np.array([t.statistic for t in tt]); out["depth"]["profile"] = dict(homD_mean=N[g1].mean(0).round(3).tolist(), noD_mean=N[g0].mean(0).round(3).tolist(), homD_se=(N[g1].std(0, ddof=1) / np.sqrt(g1.sum())).round(3).tolist(), noD_se=(N[g0].std(0, ddof=1) / np.sqrt(g0.sum())).round(3).tolist(),
    n_bins_abs_t_gt3=int((np.abs(tstat) > 3).sum()), max_abs_t=float(np.nanmax(np.abs(tstat))), max_abs_group_diff_in_tract=float(np.abs(N[g1].mean(0) - N[g0].mean(0))[tr].max()), mean_group_diff_in_tract=float((N[g1].mean(0) - N[g0].mean(0))[tr].mean()), tract_bin_sd_homD=float(N[g1][:, tr].std()), tract_bin_sd_noD=float(N[g0][:, tr].std()))
# ---- alignment metrics
rates = {}
def rate(M, num, den, mask): return float(M["M_" + num][mask].sum() / max(1.0, (M["M_" + den][mask].sum() if den else 1)))
spec = [("mq0_frac", "mq0", "n"), ("mq_lt20_frac", "mq_lt20", "n"), ("mean_mapq", "mq_sum", "n"), ("softclip_read_frac", "clip", "n"), ("softclip_base_frac", "clipbases", "bases"), ("discordant_pair_frac", "disc", "paired"), ("mate_unmapped_frac", "mate_unm", "paired"), ("mate_other_chrom_frac", "mate_other", "paired"), ("mate_far_or_wrong_orient_frac", "mate_far", "paired"), ("split_read_SA_frac", "sa", "n"), ("mismatch_per_aligned_base", "nm", "aligned"), ("duplicate_frac", "dupn", "n")]
out["alignment"] = {}
for nm, num, den in spec:
    reg = {}
    for rn, mask in (("tract", tr), ("flank", fl)):
        v = [rate(Z[s], num, den, mask) for s in plan["sample"]]; reg[rn] = cmp(v, nm)
    reg["tract_over_flank_homD"] = float(np.mean([rate(Z[s], num, den, tr) / max(1e-9, rate(Z[s], num, den, fl)) for s in plan["sample"][g1]])); reg["tract_over_flank_noD"] = float(np.mean([rate(Z[s], num, den, tr) / max(1e-9, rate(Z[s], num, den, fl)) for s in plan["sample"][g0]]))
    out["alignment"][nm] = reg
out["reads_in_tract_per_sample"] = cmp([Z[s]["M_n"][tr].sum() for s in plan["sample"]], "n")
# ---- allele balance
def ab(s, key, mq):
    L = AB[s][key]; a1 = np.array([x["a1" + ("" if mq else "_all")] for x in L], float); a2 = np.array([x["a2" + ("" if mq else "_all")] for x in L], float); tot = a1 + a2; ok = tot >= 10
    return (a1[ok] / tot[ok]), L, ok
res_ab = {}
for mq, lab in ((True, "mapq20"), (False, "all_mapq")):
    per = {}
    for s, g in zip(plan["sample"], grp):
        f, L, ok = ab(s, "D_sites", mq); per[s] = dict(group=g, n_sites=int(ok.sum()), mean_Dfrac=float(f.mean()), min_Dfrac=float(f.min()), frac_sites_ge95=float((f >= 0.95).mean()), frac_sites_le05=float((f <= 0.05).mean()), frac_sites_between_20_80=float(((f > 0.2) & (f < 0.8)).mean()))
    res_ab[lab] = dict(per_sample=per, homD_mean_Dfrac=float(np.mean([per[s]["mean_Dfrac"] for s in plan["sample"][g1]])), homD_min_of_sample_means=float(min(per[s]["mean_Dfrac"] for s in plan["sample"][g1])), homD_frac_sites_ge95=float(np.mean([per[s]["frac_sites_ge95"] for s in plan["sample"][g1]])), homD_sites_between_20_80=float(np.mean([per[s]["frac_sites_between_20_80"] for s in plan["sample"][g1]])),
                      noD_mean_Dfrac=float(np.mean([per[s]["mean_Dfrac"] for s in plan["sample"][g0]])), noD_max_of_sample_means=float(max(per[s]["mean_Dfrac"] for s in plan["sample"][g0])))
    pooled = []
    for s in plan["sample"][g1]: f, L, ok = ab(s, "D_sites", mq); pooled += f.tolist()
    res_ab[lab]["homD_pooled_site_Dfrac_quantiles_0_1_5_50"] = np.percentile(pooled, [0, 1, 5, 50]).round(4).tolist(); res_ab[lab]["homD_n_site_obs"] = len(pooled)
    # het-site calibration (genotype het in the panel; a1 = alt allele count)
    hf = []; per_h = {}
    for s, g in zip(plan["sample"], grp):
        f, L, ok = ab(s, "het_sites", mq); hf += f.tolist(); per_h[s] = (float(f.mean()) if len(f) else None, int(len(f)))
    hf = np.array(hf); res_ab[lab]["het_sites"] = dict(n_obs=int(len(hf)), mean_alt_frac=float(hf.mean()) if len(hf) else None, frac_between_30_70=float(((hf > 0.3) & (hf < 0.7)).mean()) if len(hf) else None, q05_q95=np.percentile(hf, [5, 95]).round(3).tolist() if len(hf) else None)
out["allele_balance"] = res_ab
# depth at D-specific sites relative to flank depth
sd = {}
for s, g in zip(plan["sample"], grp):
    fd = float(D["all"][list(plan["sample"]).index(s)][fl].mean()); tots = [x["tot_all"] for x in AB[s]["D_sites"]]; sd[s] = float(np.mean(tots) / fd)
out["D_site_depth_over_flank"] = dict(per_sample=sd, **cmp([sd[s] for s in plan["sample"]], "s"))
json.dump(out, open(X + "results/stageX_30x_depth.json", "w"), indent=1, default=float)
d = out["depth"]; print("N", out["n"], "tract bins", out["n_tract_bins"], "flank bins", out["n_flank_bins"])
print("tract/flank depth ratio homD %.3f +- %.3f (%.3f-%.3f) noD %.3f +- %.3f (%.3f-%.3f) MW p %.3f diff %.3f CI %s" % (d["ratio_all"]["homD_mean"], d["ratio_all"]["homD_sd"], d["ratio_all"]["homD_min"], d["ratio_all"]["homD_max"], d["ratio_all"]["noD_mean"], d["ratio_all"]["noD_sd"], d["ratio_all"]["noD_min"], d["ratio_all"]["noD_max"], d["ratio_all"]["MW_p"], d["ratio_all"]["diff"], np.round(d["ratio_all"]["diff_ci"], 3)))
print("mq20 ratio", round(d["ratio_mq20"]["homD_mean"], 3), round(d["ratio_mq20"]["noD_mean"], 3), "profile bins |t|>3:", d["profile"]["n_bins_abs_t_gt3"], "of", nb, "max |t|", round(d["profile"]["max_abs_t"], 2), "max group diff in tract", round(d["profile"]["max_abs_group_diff_in_tract"], 3), "mean diff", round(d["profile"]["mean_group_diff_in_tract"], 3))
print("mean tract depth", round(d["mean_depth_tract"]["homD_mean"], 1), round(d["mean_depth_tract"]["noD_mean"], 1), "mq0 depth", d["mq0_depth_tract"]["homD_mean"], d["mq0_depth_tract"]["noD_mean"])
for nm, v in out["alignment"].items(): print("%-30s tract homD %.4f noD %.4f p=%.3f | flank homD %.4f noD %.4f | tract/flank homD %.2f noD %.2f" % (nm, v["tract"]["homD_mean"], v["tract"]["noD_mean"], v["tract"]["MW_p"], v["flank"]["homD_mean"], v["flank"]["noD_mean"], v["tract_over_flank_homD"], v["tract_over_flank_noD"]))
for k, v in res_ab.items(): print(k, {a: b for a, b in v.items() if a != "per_sample"})
print("D-site depth/flank", {k: round(out["D_site_depth_over_flank"][k], 3) for k in ("homD_mean", "noD_mean", "MW_p")})
