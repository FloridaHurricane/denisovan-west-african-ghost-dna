# Checkpoint 4, step 1: build segment sets in hg19 (the 1000G phase 3 / Vindija / D&S build). UNTESTED-HYPOTHESIS WORK.
# TRACE BEDs are GRCh38 at 1 kb resolution -> lifted to hg19 bin by bin with UCSC hg38ToHg19 chain (pyliftover).
import pandas as pd, numpy as np, json, gzip, sys
from pyliftover import LiftOver
D="/workspace/ghost-dna/"; C=D+"checkpoint4/"
lo=LiftOver(C+"scratch/hg38ToHg19.over.chain.gz")
stats={}
def lift_bed(path):
    b=pd.read_csv(path,sep="\t",header=None,names=["c","s","e"])
    out=[]; n=0; bad={"unmapped":0,"otherchrom":0,"lenchange":0}
    for c,s,e in b.itertuples(index=False):
        for x in range(s,e,1000):
            n+=1; y=min(x+1000,e)
            a=lo.convert_coordinate(c,x); z=lo.convert_coordinate(c,y-1)
            if not a or not z: bad["unmapped"]+=1; continue
            if a[0][0]!=c or z[0][0]!=c: bad["otherchrom"]+=1; continue
            s2,e2=sorted([a[0][1],z[0][1]]); 
            if abs((e2-s2)-(y-1-x))>50: bad["lenchange"]+=1; continue
            out.append((c,s2,e2+1))
    return merge(out),n,bad
def merge(iv,gap=0):
    iv=sorted(iv,key=lambda t:(int(t[0][3:]),t[1])); m=[]
    for c,s,e in iv:
        if m and m[-1][0]==c and s<=m[-1][2]+gap: m[-1][2]=max(m[-1][2],e)
        else: m.append([c,s,e])
    return m
def bp(m): return sum(e-s for c,s,e in m)
def to_mask(m):
    d={}
    for c,s,e in m: d.setdefault(c,[]).append((s,e))
    return {c:np.array(v) for c,v in d.items()}
def intersect(a,b):
    out=[]; bd={}
    for c,s,e in b: bd.setdefault(c,[]).append((s,e))
    for c,s,e in a:
        for s2,e2 in bd.get(c,[]):
            if s2<e and e2>s: out.append([c,max(s,s2),min(e,e2)])
    return merge(out)
def subtract(a,b):
    bd={}
    for c,s,e in b: bd.setdefault(c,[]).append((s,e))
    out=[]
    for c,s,e in a:
        cur=[(s,e)]
        for s2,e2 in bd.get(c,[]):
            nxt=[]
            for x,y in cur:
                if s2>=y or e2<=x: nxt.append((x,y)); continue
                if x<s2: nxt.append((x,s2))
                if e2<y: nxt.append((e2,y))
            cur=nxt
        out+= [[c,x,y] for x,y in cur if y>x]
    return merge(out)
sets={}
for name,f in [("TRACE_shared_any","bed_shared_all6_any1hap"),("TRACE_shared_2pct","bed_shared_all6_2pct"),
               ("TRACE_YRIonly_2pct","bed_yri_only_absent_outside_YRI_2pct")]:
    m,n,bad=lift_bed(D+"overlap/results/%s.bed.gz"%f)
    sets[name]=m; stats[name]={"hg38_1kb_bins":n,"lift_dropped":bad,"hg19_bp":bp(m),"segments":len(m)}
# D&S YRI per-haplotype strict track (P>=0.9999, strict-mask overlap>=0.7), native hg19, 50 kb windows
w=pd.read_csv(D+"subtract/ds_windows_hg19_hg38.tsv.gz",sep="\t",usecols=["c","s","e","fs_YRI","mask_YRI"])
w=w[w.fs_YRI.notna()]
for th in [0.05,0.10,0.20]:
    m=merge([[c,s,e] for c,s,e in w.loc[w.fs_YRI>=th,["c","s","e"]].itertuples(index=False)])
    stats["DS_YRI_ge%.2f"%th]={"windows":int((w.fs_YRI>=th).sum()),"hg19_bp_merged":bp(m)}
    sets["DS_YRI_ge%.2f"%th]=m
for th in ["0.05","0.10","0.20"]:
    ds=sets["DS_YRI_ge"+th]
    stats["DS_ge%s_minus_shared"%th]=bp(subtract(ds,sets["TRACE_shared_any"]))
    stats["DS_ge%s_inter_shared"%th]=bp(intersect(ds,sets["TRACE_shared_any"]))
    stats["DS_ge%s_inter_TRACE_YRIonly2"%th]=bp(intersect(ds,sets["TRACE_YRIonly_2pct"]))
stats["shared_inter_YRIonly2"]=bp(intersect(sets["TRACE_shared_any"],sets["TRACE_YRIonly_2pct"]))
import pickle; pickle.dump(sets,open(C+"scratch/sets_raw.pkl","wb"))
json.dump(stats,open(C+"sets_stats_raw.json","w"),indent=1)
print(json.dumps(stats,indent=1))
