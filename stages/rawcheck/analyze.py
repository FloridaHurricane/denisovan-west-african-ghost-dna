# Method-independent raw-genotype signatures at A (disputed), B (agreement), C (control) windows. UNTESTED HYPOTHESIS; heuristic.
import pandas as pd, numpy as np, json, os, glob
from scipy import stats
R="/workspace/ghost-dna/rawcheck/"; SC=R+"scratch/"
rng=np.random.default_rng(11)
sel=pd.read_csv(R+"windows_selected.csv")
W={}; SKIP=[]
for i,r in sel.iterrows():
    fn=SC+"win/%s_%d.npz"%(r.c,r.s)
    if os.path.exists(fn):
        dd=dict(np.load(fn,allow_pickle=False))
        if len(dd["pos"])>=200: W[i]=dd
        else: SKIP.append((r.set,r.c,int(r.s),len(dd["pos"])))
def r2mat(X):
    X=X.astype(float); X=X-X.mean(1,keepdims=True); sd=np.sqrt((X**2).sum(1)); sd[sd==0]=np.nan
    c=(X@X.T)/np.outer(sd,sd); return c**2
def largest_component(adj):
    n=len(adj); seen=np.zeros(n,bool); best=0
    for s in range(n):
        if seen[s]: continue
        st=[s]; seen[s]=True; k=0
        while st:
            u=st.pop(); k+=1
            for v in np.where(adj[u]&~seen)[0]: seen[v]=True; st.append(v)
        best=max(best,k)
    return best
def metrics(d,copies,arch):
    H=d["H"]; pos=d["pos"]; priv=(d["nceu"]+d["nchb"])==0
    seg=(H.sum(1)>0)&(H.sum(1)<H.shape[1])
    H=H[seg]; pos=pos[seg]; priv=priv[seg]
    nind=len(copies); privcount=np.array([[H[priv,2*i].sum(),H[priv,2*i+1].sum()] for i in range(nind)])
    C=[];N=[]
    for i,c in enumerate(copies):
        if c==2: C+= [2*i,2*i+1]
        elif c==1: C.append(2*i+int(privcount[i,1]>privcount[i,0]))
        else: N+=[2*i,2*i+1]
    out={"n_carrier_haps":len(C),"n_noncarrier_haps":len(N),"seg_sites_per_kb":seg.sum()/50.0}
    if len(C)<2 or len(N)<4: return out
    pC=H[:,C].mean(1); pN=H[:,N].mean(1); nN=len(N); nC=len(C)
    dCN=(pC*(1-pN)+pN*(1-pC)).sum(); dNN=(2*pN*(1-pN)).sum()*nN/(nN-1); dCC=(2*pC*(1-pC)).sum()*nC/(nC-1)
    cs=(pC>=0.5)&(pN<=0.05)&priv
    out.update({"d_carrier_vs_non":dCN,"d_non_vs_non":dNN,"d_carrier_vs_carrier":dCC,"div_ratio":dCN/dNN if dNN>0 else np.nan,
                "n_cs_private":int(cs.sum())})
    if cs.sum()>=2:
        r2=r2mat(H[cs]); np.fill_diagonal(r2,np.nan)
        out["mean_r2_cs"]=float(np.nanmean(r2)); out["star_cluster"]=largest_component(np.nan_to_num(r2)>=0.8)
        p=pos[cs]; out["cs_span_kb"]=(p.max()-p.min())/1000
    else:
        out["mean_r2_cs"]=np.nan; out["star_cluster"]=int(cs.sum()); out["cs_span_kb"]=0.0
    if arch:
        der=d["der"][seg]
        for nm in ["alt","den"]:
            g=json.loads(str(d[nm]))
            def rate(mask):
                k=n=0
                for j in np.where(mask)[0]:
                    gg=g.get(str(int(pos[j])))
                    if gg is None: continue
                    n+=1; k+=der[j] in gg
                return k,n
            k1,n1=rate(cs); k2,n2=rate(priv&~cs&(H.sum(1)>0)); k3,n3=rate(~priv)
            out.update({nm+"_cs_k":k1,nm+"_cs_n":n1,nm+"_privbg_k":k2,nm+"_privbg_n":n2,nm+"_shared_k":k3,nm+"_shared_n":n3,
                        nm+"_cs_frac":k1/n1 if n1 else np.nan,nm+"_privbg_frac":k2/n2 if n2 else np.nan})
    return out
def popstats(d):
    H=d["H"]; pY=H.mean(1); nh=H.shape[1]; pE=(d["nceu"]+d["nchb"])/404.0
    dYE=(pY*(1-pE)+pE*(1-pY)).sum(); dYY=(2*pY*(1-pY)).sum()*nh/(nh-1)
    return {"pop_dYRI_Eur_Asn":dYE,"pop_dYRI_YRI":dYY,"pop_div_ratio":dYE/dYY if dYY>0 else np.nan,
            "n_hf_private_ge50":int(((pY>=0.5)&(pE==0)).sum()),"n_hf_private_ge20":int(((pY>=0.2)&(pE==0)).sum())}
rows=[]
AB=[i for i in W if sel.set[i] in ("A","B")]
copy_bank=[W[i]["n09"] for i in AB]
NDRAW=20
for i,d in W.items():
    r=sel.loc[i]; arch=bool(r.arch) and "alt" in d
    if r.set in ("A","B"):
        m=metrics(d,d["n09"],arch); m.update(popstats(d)); rows.append({"set":r.set,"c":r.c,"s":r.s,"fs_YRI":r.fs_YRI,"trace_YRI":r.trace_YRI,"rec":r.rec_cM_Mb,**m})
    else:
        H=d["H"]; priv=(d["nceu"]+d["nchb"])==0
        score=np.array([H[priv,2*k].sum()+H[priv,2*k+1].sum() for k in range(len(d["n09"]))])
        for mode in ["C_rand","C_sel"]:
            ms=[]
            for t in range(NDRAW):
                cv=copy_bank[rng.integers(len(copy_bank))]
                if mode=="C_rand": cp=rng.permutation(cv)
                else:
                    cp=np.zeros_like(cv); order=np.argsort(-score+rng.random(len(score))*1e-3); cp[order]=np.sort(cv)[::-1]
                ms.append(metrics(d,cp,arch))
            dfm=pd.DataFrame(ms)
            agg=dfm.mean(numeric_only=True).to_dict(); agg.update(popstats(d))
            # archaic counts summed over draws are not independent; keep means
            rows.append({"set":mode,"c":r.c,"s":r.s,"fs_YRI":r.fs_YRI,"trace_YRI":r.trace_YRI,"rec":r.rec_cM_Mb,**agg})
print("skipped (too few AA-polarized SNPs):",SKIP)
res=pd.DataFrame(rows); res.to_csv(R+"rawcheck_results.csv",index=False)
keys=["pop_div_ratio","n_hf_private_ge50","n_hf_private_ge20","seg_sites_per_kb","n_carrier_haps","div_ratio","d_carrier_vs_carrier","n_cs_private","star_cluster","mean_r2_cs","cs_span_kb","alt_cs_frac","den_cs_frac","alt_privbg_frac","den_privbg_frac"]
summ=res.groupby("set")[keys].median().T
cnt=res.groupby("set").size()
print("windows per set:",cnt.to_dict()); print(summ.round(3).to_string())
tests=[]
for k in ["pop_div_ratio","n_hf_private_ge50","n_hf_private_ge20","div_ratio","n_cs_private","star_cluster","mean_r2_cs","alt_cs_frac","den_cs_frac","seg_sites_per_kb"]:
    for a,b in [("A","C_rand"),("A","C_sel"),("B","C_sel"),("A","B")]:
        x=res[res.set==a][k].dropna(); y=res[res.set==b][k].dropna()
        if len(x)>2 and len(y)>2:
            u=stats.mannwhitneyu(x,y,alternative="two-sided"); tests.append({"metric":k,"cmp":a+" vs "+b,"n1":len(x),"n2":len(y),"median1":round(x.median(),4),"median2":round(y.median(),4),"p":float(u.pvalue)})
T=pd.DataFrame(tests); T.to_csv(R+"rawcheck_tests.csv",index=False); print(T.to_string())
# pooled archaic matching (A/B real counts; controls: one C_sel-style draw equivalents use mean fractions)
pool=[]
for st in ["A","B"]:
    x=res[res.set==st]
    for nm in ["alt","den"]:
        k=x[nm+"_cs_k"].sum(); n=x[nm+"_cs_n"].sum(); kb=x[nm+"_privbg_k"].sum(); nb=x[nm+"_privbg_n"].sum(); ks=x[nm+"_shared_k"].sum(); ns=x[nm+"_shared_n"].sum()
        pool.append({"set":st,"archaic":nm,"cs_match":f"{int(k)}/{int(n)}","cs_frac":k/n if n else np.nan,"private_bg_frac":kb/nb if nb else np.nan,"shared_with_Eurasians_frac":ks/ns if ns else np.nan})
for st in ["C_rand","C_sel"]:
    x=res[res.set==st]
    for nm in ["alt","den"]:
        pool.append({"set":st,"archaic":nm,"cs_match":"mean of draws","cs_frac":(x[nm+"_cs_k"]).sum()/(x[nm+"_cs_n"]).sum(),"private_bg_frac":x[nm+"_privbg_k"].sum()/x[nm+"_privbg_n"].sum(),"shared_with_Eurasians_frac":x[nm+"_shared_k"].sum()/x[nm+"_shared_n"].sum()})
P=pd.DataFrame(pool); P.to_csv(R+"rawcheck_archaic_pooled.csv",index=False); print(P.round(4).to_string())
