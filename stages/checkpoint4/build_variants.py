# Stage 2: extra threshold variants of the segment sets, lifted hg38->hg19 exactly as in build_sets.py. UNTESTED-HYPOTHESIS WORK.
import pickle, json, sys
sys.path.insert(0,"/workspace/ghost-dna/checkpoint4")
import build_sets_lib as L
from pyliftover import LiftOver
D="/workspace/ghost-dna/"; C=D+"checkpoint4/"
lo=LiftOver(C+"scratch/hg38ToHg19.over.chain.gz")
import pandas as pd
def lift_bed(path):
    b=pd.read_csv(path,sep="\t",header=None,names=["c","s","e"]); out=[]
    for c,s,e in b.itertuples(index=False):
        for x in range(s,e,1000):
            y=min(x+1000,e); a=lo.convert_coordinate(c,x); z=lo.convert_coordinate(c,y-1)
            if not a or not z or a[0][0]!=c or z[0][0]!=c: continue
            s2,e2=sorted([a[0][1],z[0][1]])
            if abs((e2-s2)-(y-1-x))>50: continue
            out.append((c,s2,e2+1))
    return L.merge(out)
raw=pickle.load(open(C+"scratch/sets_raw.pkl","rb"))
V={}
for nm,f in [("S_any","TRACE_shared_any"),("S_2pct","TRACE_shared_2pct"),("T_2pct","TRACE_YRIonly_2pct"),("D_05","DS_YRI_ge0.05"),("D_10","DS_YRI_ge0.10"),("D_20","DS_YRI_ge0.20")]:
    V[nm]=raw[f]
for nm,f in [("S_5pct","bed_shared_all6_5pct"),("S_10pct","bed_shared_all6_10pct"),("T_5pct","bed_yri_only_absent_outside_YRI_5pct"),("T_10pct","bed_yri_only_absent_outside_YRI_10pct")]:
    V[nm]=lift_bed(D+"overlap/results/%s.bed.gz"%f)
jobs=json.load(open(C+"jobs_full.json")); cov=L.merge([["chr"+c,s,e] for c,s,e in jobs])
V["COV"]=cov
J={k:[list(x) for x in v] for k,v in V.items()}
json.dump(J,open(C+"variants_hg19.json","w"))
print({k:round(L.bp(v)/1e6,2) for k,v in V.items()})
print({k:round(L.bp(L.intersect(v,cov))/1e6,2) for k,v in V.items()})
