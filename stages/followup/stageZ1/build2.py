import json, pickle, collections, math, glob
res=pickle.load(open('results/aadr_Dper.pkl','rb'))
anc=[a for a in json.load(open('results/aadr_african_ancient.json')) if 'Papua' not in a[4]]
REL=[66448912,66449229]
def pri(g):
    if g.endswith('.DG'): return 0
    if g.endswith('.SG') and '_alt' not in g and '_d.' not in g: return 1
    if g.endswith('.AG'): return 2
    return 3
ind=collections.OrderedDict()
for a in anc: ind.setdefault(a[1],[]).append(a)
rows=[]
for iid,L in ind.items():
    L=sorted(L,key=lambda a:pri(a[0]))
    st={}; used={}
    for p in REL:
        v=None
        for a in L:
            m=res.get(a[0],{})
            if p in m and pri(a[0])<3: v=2-m[p]; used[p]=a[0]; break
        st[p]=None if v is None else ('D' if v>0 else 'nonD')
    called=[x for x in st.values() if x]
    if not called: call='no data at the 2 sites'
    elif all(x=='nonD' for x in called): call='no D seen'
    elif len(called)==2 and all(x=='D' for x in called): call='D at both sites (candidate carrier)'
    elif all(x=='D' for x in called): call='D at the only covered site (weak)'
    else: call='D at one site only, other site non-D (conflicting)'
    a=L[0]
    rows.append(dict(iid=iid,group=a[2],loc=a[3],country=a[4],bp=a[5],pub=a[7],doi=a[8],repo=a[9],used=used,st={str(p):st[p] for p in REL},nCalled=len(called),call=call))
json.dump(rows,open('results/aadr_individuals_v2.json','w'),indent=0)
print(collections.Counter(r['call'] for r in rows))
for r in rows:
    if any(k in r['group'] for k in ['Mota','ShumLaka','SouthAfrica_2000','SouthAfrica_1900','Malawi_LSA']) : print(r['iid'],r['group'],r['bp'],r['st'],r['used'],r['call'])
cand=[r for r in rows if r['call'].startswith('D at both')]
print('candidates',[(r['iid'],r['group'],r['bp']) for r in cand])
