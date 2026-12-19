import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R="/workspace/ghost-dna/rawcheck/"
res=pd.read_csv(R+"rawcheck_results.csv")
order=["A","B","C_sel","C_rand"]; lab=["A disputed\n(D&S high, TRACE ~0)","B agreement\n(both high)","C controls,\nmost-private picked","C controls,\nrandom picked"]
fig,ax=plt.subplots(1,3,figsize=(14,4.6))
for a,(k,t) in zip(ax,[("div_ratio","Carrier vs non-carrier divergence\n(ratio to non-carrier vs non-carrier)"),("n_cs_private","Carrier-specific private derived variants\nper 50 kb window"),("star_cluster","Largest tightly linked cluster (r²≥0.8)\nof those variants")]):
    data=[res[res.set==s][k].dropna().values for s in order]
    a.boxplot(data,showfliers=False); 
    for j,dd in enumerate(data): a.scatter(np.full(len(dd),j+1)+np.random.uniform(-.15,.15,len(dd)),dd,s=8,alpha=.6)
    a.set_xticks(range(1,5),lab,fontsize=7.5); a.set_title(t,fontsize=9.5)
fig.suptitle("Raw 1000 Genomes genotypes at disputed vs agreed vs control windows (Yoruba; untested hypothesis, heuristic)",fontsize=10.5)
fig.tight_layout(); fig.savefig(R+"rawcheck_boxplots.png",dpi=130)
P=pd.read_csv(R+"rawcheck_archaic_pooled.csv")
fig,ax=plt.subplots(figsize=(8,4.2)); x=np.arange(len(order)); bw=0.2
for j,(nm,col) in enumerate([("alt","cs_frac"),("den","cs_frac"),("alt","private_bg_frac"),("den","private_bg_frac")]):
    v=[P[(P.set==s)&(P.archaic==nm)][col].values[0] for s in order]
    ax.bar(x+(j-1.5)*bw,100*np.array(v),bw,label={"alt":"Altai Neanderthal","den":"Denisovan"}[nm]+(" – carrier-specific variants" if col=="cs_frac" else " – other Yoruba-private variants"),hatch="" if col=="cs_frac" else "//",alpha=1 if col=="cs_frac" else .5)
ax.set_xticks(x,lab,fontsize=7.5); ax.set_ylabel("% of variants where the archaic genome\ncarries the same derived allele"); ax.legend(fontsize=7)
ax.set_title("Do the carrier haplotypes match Neanderthal or Denisovan? (untested hypothesis)",fontsize=10)
fig.tight_layout(); fig.savefig(R+"rawcheck_archaic_match.png",dpi=130)
