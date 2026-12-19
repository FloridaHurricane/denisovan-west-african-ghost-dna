import json, pickle, csv, collections
sites=json.load(open('results/D_sites_hg19_hg38.json')); d19={s['hg19']:s for s in sites}
out,rowinfo=pickle.load(open('results/tgeno_sel.pkl','rb'))
anno={r[0]:r for r in list(csv.reader(open("scratch/1240K_anno.txt"),delimiter="\t",quotechar='"'))[1:] if len(r)>30}
def dc(nm,g):
    v=out[nm].get(g); 
    if v is None or isinstance(v,str): return None
    per={}
    for (ri,sr),code in zip(rowinfo[nm],v):
        pos=int(sr[3])
        if pos not in d19 or code==3: continue
        s=d19[pos]; ref,alt=sr[4],sr[5]
        dcn = code if s['Dallele']==ref else (2-code) if s['Dallele']==alt else None
        if dcn is not None: per[pos]=dcn
    return per
res={}
for g in out['2M']:
    a=dc('2M',g) or {}; b=dc('1240K',g) or {}
    m=dict(b); m.update(a)  # union by position
    res[g]=m
pickle.dump(res,open('results/aadr_Dper.pkl','wb'))
ctl=collections.defaultdict(lambda:[0,0,0,0])
for g,m in res.items():
    a=anno.get(g); 
    try: d=float(a[10])
    except: continue
    if d<=100:
        k=a[14].split('.')[0]; x=ctl[k]
        if m: x[0]+=1; x[1]+=len(m); x[2]+=sum(m.values()); x[3]+=1 if sum(m.values())>0 else 0
for k,x in sorted(ctl.items()): print('%-16s n_ind %2d called %3d Dcopies %3d  inds_with_D %d  frac %.3f'%(k,x[0],x[1],x[2],x[3],x[2]/(2*x[1]) if x[1] else -1))
