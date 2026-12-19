import json, pickle, csv, collections, numpy as np
sites=json.load(open('results/D_sites_hg19_hg38.json')); d19={s['hg19']:s for s in sites}
G=pickle.load(open('scratch/geno_tract.pkl','rb'))
anc=json.load(open('results/aadr_african_ancient.json')); anc=[a for a in anc if 'Papua' not in a[4]]
anno={r[0]:r for r in list(csv.reader(open("scratch/1240K_anno.txt"),delimiter="\t",quotechar='"'))[1:] if len(r)>30}
def dcounts(nm):
    res,gi,ind=G[nm]; out={}
    sel=[(ri,sr) for ri,(sr,g) in res.items() if int(sr[3]) in d19]
    for gid,i in gi.items():
        called=0; D=0; per=[]
        for ri,sr in sel:
            code=res[ri][1][i]
            if code==3: per.append('.'); continue
            pos=int(sr[3]); s=d19[pos]; ref=sr[4]; alt=sr[5]
            refc=code; altc=2-code
            dc = refc if s['Dallele']==ref else altc if s['Dallele']==alt else None
            if dc is None: per.append('?'); continue
            called+=1; D+=dc; per.append(str(dc))
        out[gid]=(called,D,per)
    return out,[int(sr[3]) for ri,sr in sel]
r2,p2=dcounts('2M'); r1,p1=dcounts('1240K'); print('2M D sites',p2,'1240K',p1)
pickle.dump((r1,r2,p1,p2),open('results/aadr_dcounts.pkl','wb'))
# modern controls
cont=collections.defaultdict(lambda:[0,0,0])
for gid,a in anno.items():
    if gid not in r2: continue
    try: d=float(a[10])
    except: d=-1
    c=a[16]; g=a[14]
    called,D,per=r2[gid]
    if called==0: continue
    if d<=100 and ('.DG' in gid or '.SG' in gid or '.HO' in gid):
        grp=None
        if any(k in g for k in ['Yoruba','Mandenka','Mende','Esan','Gambian','Luhya','Mbuti','Biaka','San','Ju_hoan','Khomani','Nama','Dinka','Hadza','Luo','Bantu']): grp='modern_Africa:'+g.split('.')[0]
        elif 'French' in g or 'Han' in g or 'Sardinian' in g or 'Papuan' in g or 'Japanese' in g or 'Karitiana' in g: grp='modern_nonAfrica:'+g.split('.')[0]
        if grp: x=cont[grp]; x[0]+=1; x[1]+=called; x[2]+=D
for k,v in sorted(cont.items()): print(k,'n_ind',v[0],'called sites',v[1],'D-allele frac %.3f'%(v[2]/(2*v[1]) if v[1] else float('nan')))
