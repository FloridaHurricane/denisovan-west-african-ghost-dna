import sys, json, math, csv, collections, pickle, time, random
sys.path.insert(0,'.')
from lib_Z1 import *
from concurrent.futures import ThreadPoolExecutor
random.seed(1)
anno={r[0]:r for r in list(csv.reader(open("scratch/1240K_anno.txt"),delimiter="\t",quotechar='"'))[1:] if len(r)>30}
afr="Nigeria Ghana Mali Gambia Senegal Sierra Kenya Tanzania Ethiopia Congo Cameroon Botswana Namibia Angola Zambia Uganda Sudan Somalia Malawi Mozambique Zimbabwe Rwanda Gabon Benin Burkina Liberia Chad Niger South".split()
mod=[g for g,a in anno.items() if g.count('.') and (lambda d: d<=100)(float(a[10]) if a[10].replace('.','',1).isdigit() else 999)]
A=[g for g in mod if any(k in anno[g][16] for k in afr) and 'Papua' not in anno[g][16]]
N=[g for g in mod if g not in set(A) and anno[g][16] in ('France','Italy','China','Japan','Spain','Russia','Mexico','Peru','India','Pakistan','Papua New Guinea','Germany','United Kingdom','Brazil','Colombia')]
print(len(mod),len(A),len(N))
random.shuffle(A); random.shuffle(N); sel=A[:400]+N[:250]
G=pickle.load(open('scratch/geno_tract.pkl','rb')); out={}
for nm,gid,nsnp in [("2M",13994830,2142271),("1240K",13994829,1233013)]:
    res,gi,ind=G[nm]; rl=max(48,math.ceil(nsnp/4)); rows=sorted(res.keys()); s0,s1=rows[0],rows[-1]; u=dv(gid)
    def f(g):
        i=gi.get(g)
        if i is None: return g,None
        base=(i+1)*rl
        for att in range(3):
            try: b=rng(u,base+s0//4,base+s1//4,"tgeno_ctl_%s"%nm); break
            except Exception as e:
                if att==2: return g,None
                time.sleep(1)
        return g,[(b[j//4-s0//4]>>(6-2*(j%4)))&3 for j in rows]
    with ThreadPoolExecutor(4) as ex: out[nm]=dict(ex.map(f,sel))
    print(nm,len(out[nm]),total())
pickle.dump((out,{g:(anno[g][14],anno[g][16],anno[g][21]) for g in sel}),open('results/tgeno_ctl2.pkl','wb'))
