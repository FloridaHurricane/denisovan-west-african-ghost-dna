
import sys; sys.path.insert(0,'/workspace/ghost-dna/followup')
from step0 import *
fr = ["ghost_T625_f0.01_Na18500","ghost_T360_f0.01_Na18500","ghost_T360_f0.015_Na18500","ghost_T625_f0.015_Na18500","ghost_T625_f0.045_Na18500_Nmod14474","struct_T300_m0.0001_Na10000","base_Na18500","ghost_T625_f0.11_Na18500"]
D = {m: load(m) for m in fr}
rng = np.random.default_rng(1)
for sc,e1,e2 in [("E0",0,0),("LIT",0.01,0.006),("eps1%only",0.01,0),("delta0.6%only",0,0.006),("eps0.5%",0.005,0),("eps3%",0.03,0)]:
    res = {m: fit(D[m], e1, e2, "allele", rng, nboot=50) for m in fr}
    b = max(r["loglik"] for r in res.values())
    print("##", sc)
    for m in fr: r=res[m]; print("  %-38s dLL=%8.1f hi/mid=%.3f p=%.3f chi2=%.0f" % (m, r["loglik"]-b, r["hi_mid"], r["p_boot"], r["chi2_like"]))
# break-even eps for base and best structure (hi/mid = observed 1.483)
for m in ["base_Na18500","struct_T300_m0.0001_Na10000","ghost_T625_f0.01_Na18500"]:
    out=[]
    for e1 in [0,0.0025,0.005,0.0075,0.01,0.015,0.02]:
        r = fit(D[m], e1, 0, "allele", rng, nboot=10); out.append((e1, r["hi_mid"], round(r["loglik"],0)))
    print(m, out)
