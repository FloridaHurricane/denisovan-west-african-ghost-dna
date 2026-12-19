# Final segment sets (hg19, 0-based half-open) and the streaming job list. UNTESTED-HYPOTHESIS WORK.
import pickle, json, random, sys
sys.path.insert(0,"/workspace/ghost-dna/checkpoint4"); 
from build_sets_lib import merge, subtract, bp
C="/workspace/ghost-dna/checkpoint4/"
raw=pickle.load(open(C+"scratch/sets_raw.pkl","rb"))
S=raw["TRACE_shared_any"]
W=subtract(raw["DS_YRI_ge0.10"],S)
T=subtract(subtract(raw["TRACE_YRIonly_2pct"],S),W)
regs=json.load(open("/workspace/ghost-dna/reproduce/regions.json"))   # 600 random 250 kb hg19 windows, seed 20261216 (checkpoint 2)
rnd=random.Random(4).sample(regs,int(sys.argv[1]))
Rw=merge([["chr"+c,s,s+250000] for c,s in rnd])
R=subtract(subtract(subtract(Rw,S),W),T)
sets={"S_TRACE_shared":S,"W_DS_westafr_ge10pct":W,"T_TRACE_YRIonly_2pct":T,"R_random_rest":R}
union=merge(S+W+T+R,gap=30000)
jobs=[]
for c,s,e in union:
    x=s
    while x<e:
        y=min(e,x+500000) if e-x>600000 else e
        jobs.append([c[3:],x,y]); x=y
json.dump(sets,open(C+"sets_hg19.json","w"))
json.dump(jobs,open(C+"jobs.json","w"))
fetch_bp=sum(e-s for c,s,e in jobs)
summ={k:{"segments":len(v),"bp":bp(v)} for k,v in sets.items()}
summ["random_windows_drawn"]=len(rnd); summ["jobs"]=len(jobs); summ["fetch_span_bp"]=fetch_bp
json.dump(summ,open(C+"sets_summary.json","w"),indent=1); print(json.dumps(summ,indent=1))
