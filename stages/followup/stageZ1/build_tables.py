import json, pickle, csv, collections, math, glob
res=pickle.load(open('results/aadr_Dper.pkl','rb'))
anc=[a for a in json.load(open('results/aadr_african_ancient.json')) if 'Papua' not in a[4]]
REL=[66448912,66449229]
# individual-level merge
ind=collections.OrderedDict()
for a in anc:
    iid=a[1]; m=res.get(a[0],{})
    e=ind.setdefault(iid,{'gids':[],'group':a[2],'loc':a[3],'country':a[4],'bp':a[5],'pub':a[7],'doi':a[8],'repo':a[9],'calls':{p:[] for p in REL}})
    e['gids'].append(a[0])
    for p in REL:
        if p in m: e['calls'][p].append(2-m[p])
rows=[]
for iid,e in ind.items():
    st={}
    for p in REL:
        c=e['calls'][p]
        st[p]=None if not c else ('D' if max(c)>0 and min(c)>0 else 'nonD' if max(c)==0 else 'conflict')
    called=[v for v in st.values() if v]
    if not called: call='no data at the 2 sites'
    elif all(v=='nonD' for v in called): call='no D seen (non-carrier at %d site%s)'%(len(called),'s' if len(called)>1 else '')
    elif len(called)==2 and all(v=='D' for v in called): call='D at both sites: probable carrier'
    elif all(v=='D' for v in called): call='D at the 1 covered site: possible carrier'
    else: call='mixed / conflicting'
    rows.append(dict(iid=iid,group=e['group'],loc=e['loc'],country=e['country'],bp=e['bp'],pub=e['pub'],doi=e['doi'],repo=e['repo'],gids=e['gids'],st={str(p):st[p] for p in REL},nD=sum(1 for v in st.values() if v=='D'),nCalled=len(called),call=call))
json.dump(rows,open('results/aadr_individuals.json','w'))
tot=collections.Counter(r['call'] for r in rows); print(len(rows),tot)
# regional / age bins
def reg(r):
    c=r['country']
    if c in ('Cameroon','Democratic Republic of the Congo','Congo'): return 'Central/West-Central Africa'
    if c in ('Kenya','Tanzania','Ethiopia','Uganda','Sudan'): return 'East Africa'
    if c in ('Malawi','Zambia','South Africa','Botswana'): return 'South-Central/Southern Africa'
    return 'North Africa/Egypt/Canaries'
agg=collections.defaultdict(lambda:[0,0,0,0,0])
for r in rows:
    k=(reg(r)); x=agg[k]; x[0]+=1
    if r['nCalled']: x[1]+=1
    if r['call'].startswith('D at both'): x[2]+=1
    if r['call'].startswith('D at the 1'): x[3]+=1
    if r['call'].startswith('mixed'): x[4]+=1
for k,x in agg.items(): print(k,'indiv',x[0],'with data',x[1],'D both',x[2],'D 1site',x[3],'mixed',x[4])
for r in rows:
    if r['nCalled']>=1 and (r['call'].startswith('D at') or r['call'].startswith('mixed')): print(r['iid'],r['group'],r['bp'],r['st'],r['call'])
