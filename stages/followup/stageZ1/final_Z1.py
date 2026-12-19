import json, glob, math, collections
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sites={s['hg19']:s for s in json.load(open('results/D_sites_hg19_hg38.json'))}
def trans(s): return {s['Dallele'],s['other']} in ({'A','G'},{'C','T'})
META={ 'baa001-dr':('Ballito Bay A ("Ballito Bay boy")','KwaZulu-Natal, South Africa','~1,900 (1,888 BP)'),
 'bab001-dr':('Ballito Bay B','KwaZulu-Natal, South Africa','~2,000 (2,037 BP)'),
 'ela001-dr':('Eland Cave','Drakensberg, South Africa','~500 (491 BP)'),
 'new001-dr':('Newcastle','KwaZulu-Natal, South Africa','~450 (435 BP)'),
 'mfo001-dr':('Mfongosi','KwaZulu-Natal, South Africa','~400 (390 BP)'),
 'vaa001':('Vaalkrans Shelter (hair)','Western Cape, South Africa','~200 (indirect date)')}
CIT={'baa001-dr':'ENA PRJEB22660 / ERR2126376; Schlebusch et al. 2017 Science, doi:10.1126/science.aao6266',
 'bab001-dr':'ENA PRJEB22660 / ERR2126377; Schlebusch et al. 2017, doi:10.1126/science.aao6266',
 'ela001-dr':'ENA PRJEB22660 / ERR2126381; Schlebusch et al. 2017, doi:10.1126/science.aao6266',
 'new001-dr':'ENA PRJEB22660 / ERR2126383; Schlebusch et al. 2017, doi:10.1126/science.aao6266',
 'mfo001-dr':'ENA PRJEB22660 / ERR2126382; Schlebusch et al. 2017, doi:10.1126/science.aao6266',
 'vaa001':'ENA PRJEB40005 / ERR4507348; Coutinho et al. 2021 Am J Phys Anthropol, doi:10.1002/ajpa.24236'}
def ll(D,O,e=0.02):
    return {'D/D':D*math.log(1-e)+O*math.log(e),'D/other':(D+O)*math.log(0.5),'no D':D*math.log(e)+O*math.log(1-e)}
pri={'D/D':0.017,'D/other':0.226,'no D':0.757}
R=[]
for k in ['baa001-dr','bab001-dr','doo','ela001-dr','new001-dr','mfo001-dr','vaa001']:
    try: d=json.load(open('results/reads/%s.json'%k))
    except: continue
    obs={int(p):v for p,v in d['obs'].items()}
    cov=[p for p,o in obs.items() if o['D']+o['O']>0]
    D=sum(obs[p]['D'] for p in cov); O=sum(obs[p]['O'] for p in cov)
    tv=[p for p in cov if not trans(sites[p])]
    Dt=sum(obs[p]['D'] for p in tv); Ot=sum(obs[p]['O'] for p in tv)
    L=ll(Dt,Ot); post={g:math.exp(L[g]-max(L.values()))*pri[g] for g in L}; z=sum(post.values()); post={g:post[g]/z for g in post}
    best=max(post,key=post.get)
    call={'D/D':'carries D on both copies','D/other':'carries D on one copy','no D':'no D (non-carrier)'}[best]
    R.append(dict(key=k,name=META[k][0],loc=META[k][1],age=META[k][2],sites_cov=len(cov),reads=D+O,mean_depth=(D+O)/83,D=D,O=O,frac=D/max(1,D+O),tv_sites=len(tv),tv_reads=Dt+Ot,tv_D=Dt,tv_frac=Dt/max(1,Dt+Ot),call=call,post=post[best],cit=CIT[k],reads_in_window=d['reads_in_window']))
json.dump(R,open('results/stageZ1_read_level.json','w'),indent=1)
for r in R: print(r['key'],r['sites_cov'],r['reads'],'%.1fx'%r['mean_depth'],'%.3f'%r['frac'],'tv %d/%d'%(r['tv_D'],r['tv_reads']),r['call'],'%.3f'%r['post'])
A=json.load(open('results/aadr_individuals_v2.json'))
def reg(r):
    c=r['country']
    if c in ('Cameroon','Democratic Republic of the Congo'): return 'Central Africa\n(Cameroon, Congo)'
    if c in ('Kenya','Tanzania','Ethiopia','Uganda','Sudan'): return 'East Africa'
    if c in ('Malawi','Zambia','South Africa','Botswana'): return 'Southern Africa'
    return 'North Africa'
agg=collections.OrderedDict((k,collections.Counter()) for k in ['Central Africa\n(Cameroon, Congo)','East Africa','Southern Africa','North Africa'])
for r in A:
    c=agg[reg(r)]; c['n']+=1
    if r['nCalled']: c['data']+=1
    if r['call'].startswith('D at both'): c['both']+=1
    elif r['call'].startswith('D at the only'): c['weak']+=1
    elif r['call'].startswith('D at one'): c['conf']+=1
    elif r['call']=='no D seen': c['none']+=1
json.dump({k:dict(v) for k,v in agg.items()},open('results/stageZ1_aadr_region_summary.json','w'),indent=1)
for k,v in agg.items(): print(k.replace('\n',' '),dict(v))
# plot
fig,ax=plt.subplots(1,2,figsize=(15,7.2),gridspec_kw={'width_ratios':[1.15,1]})
a=ax[0]; names=[r['name']+'\n'+r['age']+' years old\n(%.0fx deep at the 83 spots)'%r['mean_depth'] if r['mean_depth']>=1 else r['name']+'\n'+r['age']+' years old\n(%.1fx deep)'%r['mean_depth'] for r in R]
y=list(range(len(R)))[::-1]
vals=[100*r['tv_frac'] for r in R]
cols=['#c0392b' if v>50 else '#7f8c8d' for v in vals]
a.barh(y,vals,color=cols); a.set_yticks(y); a.set_yticklabels(names,fontsize=9); a.set_xlim(0,105)
for yi,r in zip(y,R): a.text((r['tv_frac']*100-1.5) if r['tv_frac']>0.5 else r['tv_frac']*100+1.5,yi,'%d of %d reads\n%s'%(r['tv_D'],r['tv_reads'],r['call']),va='center',ha=('right' if r['tv_frac']>0.5 else 'left'),color=('white' if r['tv_frac']>0.5 else 'black'),fontsize=8.5)
a.set_xlabel('% of readable DNA pieces that match the "ghost-like" version (D)'); a.set_title('Whole genomes read letter by letter\n(only the 30 safest spots, to avoid old-DNA damage)',fontsize=11)
b=ax[1]; ks=list(agg.keys()); import numpy as np
x=np.arange(len(ks)); w=0.27
data=[agg[k]['data'] for k in ks]; both=[agg[k]['both'] for k in ks]; weak=[agg[k]['weak']+agg[k]['conf'] for k in ks]
b.bar(x-w,data,w,label='people with usable data',color='#bdc3c7'); b.bar(x,both,w,label='ghost-like version at both checked spots',color='#c0392b'); b.bar(x+w,weak,w,label='seen at only one spot (unreliable)',color='#f5b041')
b.set_xticks(x); b.set_xticklabels(ks,fontsize=9)
for xi,v in zip(x-w,data): b.text(xi,v+1,str(v),ha='center',fontsize=9)
for xi,v in zip(x,both): b.text(xi,v+1,str(v),ha='center',fontsize=9)
for xi,v in zip(x+w,weak): b.text(xi,v+1,str(v),ha='center',fontsize=9)
b.legend(fontsize=8.5,loc='upper right'); b.set_title('Rough screen of 351 ancient Africans (public table)\nonly 2 spots, patchy data, treat as hints',fontsize=11)
fig.suptitle('Stage Z1: did ancient Africans carry the chromosome-10 "ghost-like" stretch?  (UNTESTED HYPOTHESIS)',fontsize=13,fontweight='bold')
fig.text(0.5,0.01,'Result: 1 of 6 ancient South African genomes (Ballito Bay boy, ~1,900 years old) has the stretch on both copies. The stretch is therefore at least ~1,900 years old in Africa. That does not tell us how old it really is.',ha='center',fontsize=9.5)
plt.tight_layout(rect=[0,0.04,1,0.94]); plt.savefig('/workspace/ghost-dna/followup/plots/stageZ1_ancient_africa.png',dpi=130)
