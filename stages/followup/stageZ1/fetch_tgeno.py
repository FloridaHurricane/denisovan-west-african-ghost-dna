import sys, json, math, csv, collections, pickle, time
sys.path.insert(0,'.')
from lib_Z1 import *
from concurrent.futures import ThreadPoolExecutor
sites=json.load(open('results/D_sites_hg19_hg38.json')); d19={s['hg19']:s for s in sites}
anno={r[0]:r for r in list(csv.reader(open("scratch/1240K_anno.txt"),delimiter="\t",quotechar='"'))[1:] if len(r)>30}
anc=json.load(open('results/aadr_african_ancient.json')); anc=[a for a in anc if 'Papua' not in a[4]]
ancids={a[0] for a in anc}
# controls
ctl=collections.defaultdict(list)
for gid,a in anno.items():
    try: d=float(a[10])
    except: continue
    g=a[14]
    if d<=100 and ('.DG' in gid or '.SG' in gid):
        for k in ['Yoruba','Mandenka','Mbuti','Ju_hoan_North','Biaka','Mende','Gambian','Luhya','French','Han','Papuan','Sardinian','Karitiana','Japanese','Khomani','Dinka']:
            if g.split('.')[0]==k or g.startswith(k+'.'): ctl[k].append(gid)
sel=set(ancids)
for k,v in ctl.items(): sel.update(v[:10])
print('ctl',{k:len(v) for k,v in ctl.items()}, 'selected',len(sel))
G=pickle.load(open('scratch/geno_tract.pkl','rb'))
out={}
for nm,gid,rowkey in [("2M",13994830,"2M"),("1240K",13994829,"1240K")]:
    res,gi,ind=G[rowkey]; nsnp=int(open('results/nsnp_%s.txt'%nm).read()) if False else (2142271 if nm=="2M" else 1233013)
    rl=max(48,math.ceil(nsnp/4)); rows=sorted(res.keys()); s0,s1=rows[0],rows[-1]
    u=dv(gid); t0=time.time()
    def f(g):
        i=gi.get(g)
        if i is None: return g,None
        base=(i+1)*rl
        for att in range(3):
            try:
                b=rng(u,base+s0//4,base+s1//4,"tgeno_%s"%nm); break
            except Exception as e:
                if att==2: return g,"ERR "+str(e)[:80]
                time.sleep(1)
        vals=[]
        for j in rows:
            k=j-s0//4*4; byte=b[j//4-s0//4]; vals.append((byte>>(6-2*(j%4)))&3)
        return g,vals
    with ThreadPoolExecutor(4) as ex: rr=list(ex.map(f,sorted(sel)))
    out[nm]={g:v for g,v in rr}
    errs=[v for g,v in rr if isinstance(v,str)]; print(nm,'done',len(rr),'errors',len(errs),errs[:2],'%.0fs'%(time.time()-t0),'bytes',total())
pickle.dump((out,{nm:[ (ri,res[ri][0]) for ri in sorted(G[nm][0])] for nm in ['2M','1240K'] for res in [G[nm][0]]}),open('results/tgeno_sel.pkl','wb'))
