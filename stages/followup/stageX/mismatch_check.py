# Is the excess alignment mismatch rate in homD tract explained by the genotypes in the phased 30x panel? (adds to results/stageX_30x_depth.json)
import json, gzip, numpy as np
X = "/workspace/ghost-dna/followup/stageX/"; T0, T1 = 64664651, 64698911
out = json.load(open(X + "results/stageX_30x_depth.json")); H = json.load(open(X + "scratch/headers.json"))["panelchr10"]; ix = {s: i for i, s in enumerate(H)}
samples = list(out["samples"]); grpv = out["samples"]; cnt = {s: 0.0 for s in samples}; nsnv = 0
for l in gzip.open(X + "scratch/panel_main.vcf.gz", "rt"):
    f = l.split("	"); pos = int(f[1])
    if not (T0 <= pos <= T1) or len(f[3]) != 1 or any(len(a) != 1 for a in f[4].split(",")): continue
    nsnv += 1
    for s in samples:
        gt = f[9 + ix[s]].split(":")[0].replace("|", "/").split("/"); cnt[s] += sum(1 for g in gt if g not in (".", "0"))
TL = T1 - T0 + 1; Z = {s: np.load(X + "results/per_sample/%s.npz" % s) for s in samples}
b0, b1 = out["tract_bins"]; tr = np.zeros(len(Z[samples[0]]["D_all"]), bool); tr[b0:b1 + 1] = True
obs = {s: float(Z[s]["M_nm"][tr].sum() / Z[s]["M_aligned"][tr].sum()) for s in samples}; exp = {s: cnt[s] / 2 / TL for s in samples}
g = lambda grp, d: float(np.mean([d[s] for s in samples if grpv[s] == grp]))
out["mismatch_check"] = dict(n_panel_snvs_in_tract=nsnv, expected_SNV_alt_rate_homD=g("homD", exp), expected_SNV_alt_rate_noD=g("noD", exp), observed_tract_mismatch_homD=g("homD", obs), observed_tract_mismatch_noD=g("noD", obs), corr_obs_vs_exp=float(np.corrcoef([exp[s] for s in samples], [obs[s] for s in samples])[0, 1]), per_sample={s: dict(expected=exp[s], observed=obs[s]) for s in samples})
json.dump(out, open(X + "results/stageX_30x_depth.json", "w"), indent=1); print({k: v for k, v in out["mismatch_check"].items() if k != "per_sample"})
