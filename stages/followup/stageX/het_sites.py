import gzip, json, numpy as np, pandas as pd
X = "/workspace/ghost-dna/followup/stageX/"; SC = X + "scratch/"; H = json.load(open(SC + "headers.json"))["panelchr10"]; col = {s: i for i, s in enumerate(H)}
plan = pd.read_csv(X + "results/stageW_30x_sample_plan.tsv", sep="\t"); S = list(plan["sample"]); T0, T1 = 64664651, 64698911
out = {s: [] for s in S}; rng = np.random.default_rng(3)
for l in gzip.open(SC + "panel_main.vcf.gz"):
    f = l.decode().rstrip("\n").split("\t")
    if len(f) < 10 or len(f[3]) != 1 or len(f[4]) != 1: continue
    p = int(f[1])
    if not (T0 <= p <= T1): continue
    for s in S:
        g = f[9 + col[s]].split(":")[0]
        if g in ("0|1", "1|0"): out[s].append((p, f[4], f[3]))
for s in S:
    if len(out[s]) > 80: out[s] = [out[s][i] for i in sorted(rng.choice(len(out[s]), 80, replace=False))]
json.dump(out, open(X + "results/het_sites_20.json", "w")); print({s: len(v) for s, v in out.items()})
