import pandas as pd, numpy as np, json
POPS=['wafr','eafr','eur','eas','sas','ocn']
T={k:pd.read_csv(f'slim/{k}.slim.tsv.gz',sep='\t') for k in POPS}
NH={k:int(T[k].ID.nunique()) for k in POPS}
CH=[f'chr{i}' for i in range(1,23)]
CS=dict((l.split()[0],int(l.split()[1])) for l in open('extracted/trace_zenodo/data/metadata/hg38.chrom.sizes'))
cnt={}
for c in CH:
    nb=CS[c]//1000+2
    for k in POPS:
        d=T[k][T[k].chrom==c]
        for lab in ['Ghost','NEA','DEN']:
            a=np.zeros(nb+1,dtype=np.int32); dd=d[d.assign_label==lab]
            np.add.at(a,dd.start.values//1000,1); np.add.at(a,dd.end.values//1000,-1)
            cnt[(c,k,lab)]=np.cumsum(a)[:nb]
excl=pd.read_csv('extracted/trace_zenodo/data/metadata/centromeres_grch38.singer_exclude_regions.bed',sep='\t',header=None)
call={}
for c in CH:
    m=np.ones(len(cnt[(c,'wafr','Ghost')]),bool)
    for _,r in excl[excl[0]==c].iterrows(): m[int(r[1])//1000:int(np.ceil(r[2]/1000))]=False
    call[c]=m
G=lambda c,k: cnt[(c,k,'Ghost')]
A=lambda c,k: cnt[(c,k,'Ghost')]+cnt[(c,k,'NEA')]+cnt[(c,k,'DEN')]
OOA=['eur','eas','sas','ocn']
def mk(c):
    S={}
    g=lambda k: G(c,k); f=lambda k: G(c,k)/NH[k]
    S['shared_all6_ghost_any1hap']=np.logical_and.reduce([g(k)>0 for k in POPS])
    S['shared_all6_ghost_2pct']=np.logical_and.reduce([f(k)>=0.02 for k in POPS])
    S['shared_5_excl_OCN_ghost_any1hap']=np.logical_and.reduce([g(k)>0 for k in POPS if k!='ocn'])
    S['shared_5_excl_OCN_ghost_2pct']=np.logical_and.reduce([f(k)>=0.02 for k in POPS if k!='ocn'])
    afr=(g('wafr')>0)|(g('eafr')>0)
    out=np.logical_or.reduce([g(k)>0 for k in OOA])
    S['ghost_in_Afr_and_any_OOA']=afr&out
    S['ghost_Afr_only_absent_OOA']=(g('wafr')>0)&~out
    S['ghost_wAFR_only_absent_eAFR_and_OOA']=(g('wafr')>0)&~out&(g('eafr')==0)
    a=lambda k:A(c,k)
    S['anylabelafr_all6_any1hap']=np.logical_and.reduce([a(k)>0 for k in POPS])
    S['anylabelafr_5_excl_OCN_any1hap']=np.logical_and.reduce([a(k)>0 for k in POPS if k!='ocn'])
    S['anylabelafr_in_Afr_and_any_OOA']=((a('wafr')>0)|(a('eafr')>0))&np.logical_or.reduce([a(k)>0 for k in OOA])
    S['wafr_ghost_any']=g('wafr')>0
    S['any_pop_ghost_any']=np.logical_or.reduce([g(k)>0 for k in POPS])
    return {k:v&call[c] for k,v in S.items()}
M={c:mk(c) for c in CH}
setbp={s:int(sum(M[c][s].sum() for c in CH))*1000 for s in M['chr1']}
callbp=int(sum(call[c].sum() for c in CH))*1000
print('callable',callbp); print(setbp)
R=pd.read_csv('results/catalog203_trace_overlap.tsv',sep='\t')
def br(s,e): return int(s//1000), int(np.ceil(e/1000))
for s in M['chr1']:
    vals=[]
    for _,r in R.iterrows():
        b0,b1=br(r.hg38_start,r.hg38_end); vals.append(float(M[r.chrom][s][b0:b1].mean()))
    R[s+'_frac']=vals
# block D exact
b0,b1=br(64664651,64698911)
blockD_bins={s:dict(bins=int(b1-b0),bins_in_set=int(M['chr10'][s][b0:b1].sum())) for s in M['chr1']}
print('blockD',blockD_bins)
# per-stretch geographic class by haplotype coverage >=50%
def geo(r):
    afr=max(r.wafr_Ghost_haps_cov50, r.eafr_Ghost_haps_cov50)>0
    ooa=max(r[k+'_Ghost_haps_cov50'] for k in OOA)>0
    if afr and ooa: return 'ghost_Africa_and_outside'
    if afr: return 'ghost_Africa_only'
    if ooa: return 'ghost_outside_Africa_only'
    return 'no_ghost_hap_cov50'
R['ghost_geo_class']=R.apply(geo,axis=1)
def geo2(r):
    afr=max(r.wafr_Ghost_haps_cov50, r.eafr_Ghost_haps_cov50, r.wafr_NEA_haps_cov50, r.eafr_NEA_haps_cov50, r.wafr_DEN_haps_cov50, r.eafr_DEN_haps_cov50)>0
    ooa=max(r[k+'_'+l+'_haps_cov50'] for k in OOA for l in ['Ghost','NEA','DEN'])>0
    if afr and ooa: return 'archaicLabel_Africa_and_outside'
    if afr: return 'archaicLabel_Africa_only'
    if ooa: return 'archaicLabel_outside_Africa_only'
    return 'no_archaicLabel_hap_cov50'
R['anylabelafr_geo_class']=R.apply(geo2,axis=1)
R['den_ge_34_15']=R.d_blk_ord>=34.15
R.to_csv('results/catalog203_trace_overlap.tsv',sep='\t',index=False)
groups={'Denisovan-looking':R.cat=='Denisovan-looking','Denisovan-looking_ge34.15':(R.cat=='Denisovan-looking')&R.den_ge_34_15,'Neanderthal-only':R.cat=='Neanderthal-only','both':R.cat=='both','neither':R.cat=='neither','ALL203':R.cat.notna()}
res={}
for gname,gm in groups.items():
    g=R[gm]; d=dict(n=int(len(g)))
    for s in M['chr1']:
        fr=g[s+'_frac']
        d[s]=dict(stretches_any_overlap=int((fr>0).sum()),stretches_ge50pct=int((fr>=0.5).sum()),bp_overlap_fraction=round(float((fr*g.len_bp).sum()/g.len_bp.sum()),4))
    d['ghost_geo_class_hapcov50']=g.ghost_geo_class.value_counts().to_dict()
    d['anylabelafr_geo_class_hapcov50']=g.anylabelafr_geo_class.value_counts().to_dict()
    d['wafr_ghost_haps_cov50_gt0']=int((g.wafr_Ghost_haps_cov50>0).sum())
    res[gname]=d
    print('==',gname,d['n']); print('  geo ghost:',d['ghost_geo_class_hapcov50']); print('  geo anylabel:',d['anylabelafr_geo_class_hapcov50'])
    for s in M['chr1']:
        x=d[s]; print(f"  {s}: any {x['stretches_any_overlap']}, >=50% {x['stretches_ge50pct']}, bp {x['bp_overlap_fraction']}")
# circular-shift null within chromosome
rng=np.random.default_rng(20261218)
NS=1000
nulls={}
for s in ['shared_all6_ghost_any1hap','shared_all6_ghost_2pct','shared_5_excl_OCN_ghost_any1hap','ghost_in_Afr_and_any_OOA','ghost_Afr_only_absent_OOA','anylabelafr_all6_any1hap','wafr_ghost_any','any_pop_ghost_any']:
    nulls[s]={}
    for gname in ['Denisovan-looking','Denisovan-looking_ge34.15','neither','ALL203']:
        g=R[groups[gname]]
        obs_any=int((g[s+'_frac']>0).sum()); obs_bp=float((g[s+'_frac']*g.len_bp).sum()/g.len_bp.sum())
        na=np.zeros(NS); nb=np.zeros(NS)
        shifts={c:rng.integers(1000,int(call[c].sum())-1000,NS) for c in g.chrom.unique()}
        for _,r in g.iterrows():
            c=r.chrom; b0,b1=br(r.hg38_start,r.hg38_end); w=b1-b0
            n=len(M[c][s]); sh=shifts[c]
            for i in range(NS):
                idx=(np.arange(b0,b1)+sh[i])%n
                fr=M[c][s][idx].mean(); na[i]+=fr>0; nb[i]+=fr*(r.hg38_end-r.hg38_start)
        nb/=g.len_bp.sum()
        nulls[s][gname]=dict(obs_stretches_any=obs_any,null_mean_stretches_any=round(float(na.mean()),2),null_95pct=[float(np.percentile(na,2.5)),float(np.percentile(na,97.5))],p_enrichment_any=round(float((1+(na>=obs_any).sum())/(NS+1)),4),
            obs_bp_fraction=round(obs_bp,4),null_mean_bp_fraction=round(float(nb.mean()),4),p_enrichment_bp=round(float((1+(nb>=obs_bp).sum())/(NS+1)),4))
        print('null',s,gname,nulls[s][gname])
json.dump(dict(set_bp=setbp,callable_bp=callbp,groups=res,blockD_exact_bins=blockD_bins,null=nulls),open('results/classify_null.json','w'),indent=1)
