import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
O="/workspace/ghost-dna/subtract/"
w=pd.read_csv(O+"windows_with_trace.tsv.gz",sep="\t")
fig,ax=plt.subplots(1,2,figsize=(11,4.6))
for a,(col,t) in zip(ax,[("fs_YRI","D&S strict (P>=0.9999)"),("f9_YRI","D&S loose (P>=0.9)")]):
    d=w[w[col].notna()&w.trace_YRI.notna()]
    hb=a.hexbin(d[col],d.trace_YRI,gridsize=45,bins="log",cmap="viridis",mincnt=1)
    rho=d[[col,"trace_YRI"]].corr(method="spearman").iloc[0,1]
    a.set_xlabel(t+" ghost frequency, Yoruba (50 kb windows)"); a.set_ylabel("TRACE ghost frequency, Yoruba")
    a.set_title("Spearman rho = %.3f, n = %d windows"%(rho,len(d)),fontsize=10)
    plt.colorbar(hb,ax=a,label="windows (log)")
fig.suptitle("Do the two methods put Yoruba ghost DNA in the same places? (untested hypothesis)",fontsize=11)
fig.tight_layout(); fig.savefig(O+"ds_vs_trace_hexbin.png",dpi=130)
s=pd.read_csv(O+"subtraction.csv"); s=s[(s.track=="fs")&(s.set=="shared_all6")]
th=["any1hap","2pct","5pct","10pct"]; lab=["any 1 hap","2%","5%","10%"]
fig,ax=plt.subplots(1,2,figsize=(11,4.4))
x=np.arange(4); bw=0.38
for i,pop in enumerate(["YRI","MSL"]):
    d=s[s["pop"]==pop].set_index("threshold").loc[th]
    ax[0].bar(x+(i-0.5)*bw,100*d.DS_signal_frac_in_set,bw,label=pop+" observed")
    ax[0].scatter(x+(i-0.5)*bw,100*d.shift_null_mean,color="k",marker="_",s=300,zorder=3,label="shift-null mean" if i==0 else None)
    ax[1].bar(x+(i-0.5)*bw,100*d.DS_signal_remaining,bw,label=pop)
ax[0].set_xticks(x,lab); ax[0].set_xlabel("TRACE shared-in-all-6 threshold"); ax[0].set_ylabel("% of D&S archaic signal (freq x bp)"); ax[0].set_title("D&S signal inside TRACE's shared ghost set",fontsize=10); ax[0].legend(fontsize=8)
ax[1].set_xticks(x,lab); ax[1].set_ylim(95,100.2); ax[1].set_ylabel("% remaining after subtraction"); ax[1].set_title("What is left after removing the shared set",fontsize=10); ax[1].legend(fontsize=8)
for xi,v in zip(x,s[s["pop"]=="YRI"].set_index("threshold").loc[th].DS_signal_remaining): ax[1].text(xi-bw/2,100*v+0.05,"%.1f"%(100*v),ha="center",fontsize=8)
fig.suptitle("Subtract and see what's left: West African ArchIE signal vs TRACE all-human ghost (untested hypothesis)",fontsize=11)
fig.tight_layout(); fig.savefig(O+"subtraction_bars.png",dpi=130)
# extra numbers
a=pd.read_csv(O+"ds_windows_hg19_hg38.tsv.gz",sep="\t")
bad=~(a.lift_status.str.startswith("ok")&(a.c38==a.c))
print("failed/dropped",int(bad.sum()),"of",len(a),"; of those with mask>=0.7 in YRI:",int((bad&(a.mask_YRI>=0.7)).sum()),"MSL:",int((bad&(a.mask_MSL>=0.7)).sum()))
print("dropped windows' strict YRI signal share: %.4f"%(a.loc[bad,"fs_YRI"].sum()/a.fs_YRI.sum()))
