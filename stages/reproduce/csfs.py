# CSFS (Durvasula & Sankararaman 2020 definition) on a random genome subset. UNTESTED-HYPOTHESIS reproduction.
import numpy as np, json, glob, os
from scipy.special import gammaln
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R="/workspace/ghost-dna/reproduce/"; SC=R+"scratch/"
files=sorted(glob.glob(SC+"reg/*.npz")); RLEN=250000
import collections
regs=json.load(open(R+"regions.json")); NALL=len(regs)
nodata=set(l.strip() for l in open(SC+"nodata.txt"))
done_names=set(os.path.basename(f) for f in files)|nodata
allc=collections.Counter(r[0] for r in regs)
donec=collections.Counter(r[0] for r in regs if "%s_%d.npz"%(r[0],r[1]) in done_names)
WCHR={c:allc[c]/donec[c] for c in donec}
sizes=json.load(open(R+"pop_sizes.json"))
GENOME=2881033286  # hg19 autosomes (sum chr1-22)
rng=np.random.default_rng(1)
import sys
WEIGHT=len(sys.argv)>1 and sys.argv[1]=="weighted"
TAG="_weighted" if WEIGHT else ""
def hyper(n,m):
    k=np.arange(n+1)[:,None]; j=np.arange(m+1)[None,:]
    with np.errstate(invalid="ignore"):
        lp=gammaln(k+1)-gammaln(j+1)-gammaln(k-j+1)+gammaln(n-k+1)-gammaln(m-j+1)-gammaln(n-k-m+j+1)-(gammaln(n+1)-gammaln(m+1)-gammaln(n-m+1))
    P=np.exp(lp); P[(j>k)|(m-j>n-k)]=0; return np.nan_to_num(P)
blocks={p:[] for p in sizes}; blocks_hc={p:[] for p in sizes}; blocks_draw={p:[] for p in sizes}
nsites=0; BAD=[]
for f in files:
    try:
        d=dict(np.load(f)); A=d["arch"][:,0]; hc=d["hiconf"]
    except Exception as e:
        print("skip unreadable",f,e); BAD.append(f); continue
    w=np.where(A==2,1.0,np.where(A==1,0.5,0.0)); w[A<0]=0
    draw=np.where(A==2,1.0,np.where(A==1,(rng.random(len(A))<0.5).astype(float),0.0)); draw[A<0]=0
    nsites+=int((A>=0).sum())
    for p,N in sizes.items():
        n=2*N; k=d["dc_"+p]; ok=(k>0)&(k<n)
        wr=WCHR[os.path.basename(f).split("_")[0]] if WEIGHT else 1.0
        blocks[p].append(wr*np.bincount(k[ok],weights=w[ok],minlength=n+1)[:n+1])
        blocks_hc[p].append(wr*np.bincount(k[ok&hc],weights=w[ok&hc],minlength=n+1)[:n+1])
        blocks_draw[p].append(wr*np.bincount(k[ok],weights=draw[ok],minlength=n+1)[:n+1])
B=len(files)-len(BAD); bp=(NALL if WEIGHT else (B+len(nodata)))*RLEN; scale=GENOME/bp
def stats(c,n):
    x=np.arange(n+1)/n; c=c.copy(); c[0]=c[n]=0
    mid=(x>=0.2)&(x<=0.8); hi=(x>0.8)&(x<1); lo=(x>0)&(x<0.2); allb=(x>0)&(x<1)
    sm=np.convolve(c[1:n],np.ones(9)/9,mode="valid")
    return {"hi_over_mid":c[hi].mean()/c[mid].mean(),"lo_over_mid":c[lo].mean()/c[mid].mean(),
            "last_over_mean":c[n-1]/c[allb].mean(),"first_over_mean":c[1]/c[allb].mean(),"min_smoothed_over_mean":sm.min()/c[allb].mean(),
            "mid_mean_count":c[mid].mean(),"total":c[allb].sum()}
def jack(blks,n,proj=None):
    X=np.array(blks); tot=X.sum(0)
    f=(lambda c: c@proj) if proj is not None else (lambda c:c)
    full=stats(f(tot),proj.shape[1]-1 if proj is not None else n)
    reps=[stats(f(tot-X[i]),proj.shape[1]-1 if proj is not None else n) for i in range(len(X))]
    se={k:float(np.sqrt((len(X)-1)/len(X)*np.sum((np.array([r[k] for r in reps])-np.mean([r[k] for r in reps]))**2))) for k in full}
    binse=np.sqrt((len(X)-1)/len(X)*np.sum([(f(tot-X[i])-f(tot)*(len(X)-1)/len(X))**2 for i in range(len(X))],axis=0))
    return f(tot),full,se,binse
out={"weighted_by_chromosome":WEIGHT,"regions_with_data":B,"regions_no_data":len(nodata),"regions_drawn":NALL,"regions":B,"region_bp":RLEN,"sampled_bp":bp,"genome_scale_factor":scale,"vindija_called_sites_all":nsites,"pops":{}}
P100={}
for p,N in sizes.items():
    n=2*N; P=hyper(n,100); P100[p]=P
    c,s,se,_=jack(blocks[p],n)
    cp,sp,sep,_=jack(blocks[p],n,P)
    chc,shc,sehc,_=jack(blocks_hc[p],n,P)
    cd,sd,sed,_=jack(blocks_draw[p],n,P)
    out["pops"][p]={"n_chrom":n,"full":{k:[round(s[k],4),round(se[k],4)] for k in s},
        "proj50":{k:[round(sp[k],4),round(sep[k],4)] for k in sp},
        "proj50_hiconfAA":{k:[round(shc[k],4),round(sehc[k],4)] for k in shc},
        "proj50_randomdraw":{k:[round(sd[k],4),round(sed[k],4)] for k in sd},
        "proj50_mid_mean_genome_scaled":[round(sp["mid_mean_count"]*scale,1),round(sep["mid_mean_count"]*scale,1)]}
n=2*sizes["YRI"]; c,_,_,se=jack(blocks["YRI"],n)
sm=np.convolve(c[1:n],np.ones(9)/9,mode="valid")
out["YRI_full_genome_scaled"]={"bin1":[round(c[1]*scale),round(se[1]*scale)],"bin215":[round(c[n-1]*scale),round(se[n-1]*scale)],"mean_all_bins":round(c[1:n].mean()*scale),"min_9bin_smoothed":round(sm.min()*scale),"argmin_bin":int(np.argmin(sm)+5),
  "published_figS4a_approx":{"bin1":25000,"bin215_vindija":23000,"mean_line":5500,"trough":4000}}
print("YRI full genome-scaled",out["YRI_full_genome_scaled"])
json.dump(out,open(R+"csfs_summary"+TAG+".json","w"),indent=1)
# CSV of bins
import csv
with open(R+"csfs_bins"+TAG+".csv","w",newline="") as fh:
    wr=csv.writer(fh); wr.writerow(["pop","n_chrom","k","count_subset","jackknife_se","count_genome_scaled","proportion"])
    for p,N in sizes.items():
        n=2*N; c,_,_,se=jack(blocks[p],n)
        for k in range(1,n): wr.writerow([p,n,k,round(c[k],2),round(se[k],2),round(c[k]*scale,1),round(c[k]/c[1:n].sum(),6)])
    for p in sizes:
        c,_,_,se=jack(blocks[p],2*sizes[p],P100[p])
        for k in range(1,100): wr.writerow([p+"_proj50",100,k,round(c[k],2),round(se[k],2),round(c[k]*scale,1),round(c[k]/c[1:100].sum(),6)])
# plots
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
n=2*sizes["YRI"]; c,_,_,se=jack(blocks["YRI"],n)
k=np.arange(1,n)
ax[0].errorbar(k,c[1:n]*scale,yerr=se[1:n]*scale,fmt="o",ms=2.5,lw=.6,color="k",label="our YRI CSFS (Vindija), scaled to genome, ±1 jackknife SE")
ax[0].axhline((c[1:n]*scale).mean(),color="k",lw=1)
ax[0].scatter([1,215],[25000,23000],marker="x",s=60,color="r",zorder=4,label="D&S fig. S4a, approx. read-off (bin 1 ≈25k, bin 215 ≈23k)")
ax[0].axhline(5500,color="r",ls="--",lw=1,label="D&S fig. S4a mean line ≈5,500 (approx.)")
ax[0].axhspan(3800,4200,color="r",alpha=.12,label="D&S fig. S4a trough ≈4,000 (approx.)")
ax[0].set_xlabel("derived allele count in 216 YRI chromosomes"); ax[0].set_ylabel("SNPs (subset count x genome scale)"); ax[0].set_title("CSFS in Yoruba, conditioned on Vindija derived",fontsize=10); ax[0].legend(fontsize=7)
for p,col in zip(["YRI","MSL","ESN","GWD","CEU","CHB"],["k","tab:orange","tab:green","tab:purple","tab:blue","tab:cyan"]):
    cp,_,_,sep=jack(blocks[p],2*sizes[p],P100[p]); y=cp[1:100]/cp[1:100].mean()
    ax[1].plot(np.arange(1,100),y,"-",lw=1.2 if p in("YRI","CEU") else .7,color=col,label=p)
ax[1].axhline(1,color="gray",ls=":"); ax[1].set_ylim(0,6)
ax[1].set_xlabel("derived allele count (projected to 50 individuals = 100 chromosomes)"); ax[1].set_ylabel("count / mean count (1 = flat, no-gene-flow expectation)")
ax[1].set_title("Shape across populations (flat = theory without gene flow)",fontsize=10); ax[1].legend(fontsize=7,ncol=3)
fig.suptitle("Reproducing Durvasula & Sankararaman 2020: CSFS on a %.0f Mb random subset (%d x 250 kb) — untested hypothesis"%(bp/1e6,B),fontsize=10.5)
fig.tight_layout(); fig.savefig(R+"csfs_reproduction"+TAG+".png",dpi=130)
print(json.dumps({"regions":B,"sampled_Mb":bp/1e6,"scale":round(scale,2)}))
for p in sizes:
    o=out["pops"][p]; print(p,"n",o["n_chrom"],"FULL",{k:v for k,v in o["full"].items() if k!="total"},"\n   PROJ50",{k:v for k,v in o["proj50"].items()},"\n   mid_mean_genome",o["proj50_mid_mean_genome_scaled"],"hiconf hi/mid",o["proj50_hiconfAA"]["hi_over_mid"],"draw hi/mid",o["proj50_randomdraw"]["hi_over_mid"])
