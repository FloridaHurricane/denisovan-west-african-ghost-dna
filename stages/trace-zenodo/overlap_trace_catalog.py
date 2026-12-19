import pandas as pd, numpy as np, json, gzip, collections
POPS=['wafr','eafr','eur','eas','sas','ocn']
LAB=['Ghost','NEA','DEN','NONE']
D={k:pd.read_csv(f'slim/{k}.slim.tsv.gz',sep='\t') for k in POPS}
NH={k:int(D[k].ID.nunique()) for k in POPS}
CH=[f'chr{i}' for i in range(1,23)]
CS=dict((l.split()[0],int(l.split()[1])) for l in open('extracted/trace_zenodo/data/metadata/hg38.chrom.sizes'))
# 1kb-bin haplotype counts per chrom/pop/label
cnt={}
for c in CH:
    L=int(CS[c])
    nb=L//1000+2
    for k in POPS:
        d=D[k][D[k].chrom==c]
        for lab in LAB:
            a=np.zeros(nb+1,dtype=np.int32)
            dd=d[d.assign_label==lab]
            np.add.at(a, dd.start.values//1000, 1); np.add.at(a, dd.end.values//1000, -1)
            cnt[(c,k,lab)]=np.cumsum(a)[:nb]
# callable mask: SINGER exclude
excl=pd.read_csv('extracted/trace_zenodo/data/metadata/centromeres_grch38.singer_exclude_regions.bed',sep='\t',header=None,comment='#')
call={}
for c in CH:
    nb=len(cnt[(c,'wafr','Ghost')]); m=np.ones(nb,bool)
    for _,r in excl[excl[0]==c].iterrows():
        m[int(r[1])//1000:int(np.ceil(r[2]/1000))]=False
    call[c]=m
fg=lambda c,k: cnt[(c,k,'Ghost')]/NH[k]
def shared_mask(c, thr, pops=POPS):
    m=np.ones(len(call[c]),bool)
    for k in pops:
        f=fg(c,k)
        m &= (f>0) if thr==0 else (f>=thr)
    return m & call[c]
def afr_only_mask(c, thr):
    m=(fg(c,'wafr')>0) if thr==0 else (fg(c,'wafr')>=thr)
    for k in ['eur','eas','sas','ocn']:
        m &= cnt[(c,k,'Ghost')]==0
    return m & call[c]
def yri_only_strict(c, thr):
    m=afr_only_mask(c,thr) & (cnt[(c,'eafr','Ghost')]==0)
    return m
def afr_any_label_shared(c, thr):
    # bins where every pop has >=thr of haplotypes with ANY archaic label (Ghost/NEA/DEN)
    m=np.ones(len(call[c]),bool)
    for k in POPS:
        tot=sum(cnt[(c,k,l)] for l in ['Ghost','NEA','DEN'])/NH[k]
        m &= (tot>0) if thr==0 else (tot>=thr)
    return m & call[c]
SETS={}
for t,nm in [(0,'any1hap'),(0.02,'2pct'),(0.05,'5pct'),(0.10,'10pct')]:
    SETS[f'shared_all6_ghost_{nm}']=lambda c,t=t: shared_mask(c,t)
    SETS[f'shared_all6_anylabelafr_{nm}']=lambda c,t=t: afr_any_label_shared(c,t)
for t,nm in [(0,'any1hap'),(0.02,'2pct'),(0.05,'5pct')]:
    SETS[f'wafr_ghost_absent_outside_Africa_{nm}']=lambda c,t=t: afr_only_mask(c,t)
    SETS[f'wafr_ghost_absent_outside_wAFR_{nm}']=lambda c,t=t: yri_only_strict(c,t)
# compare with earlier beds
prev={}
import os
for nm in ['any1hap','2pct','5pct','10pct']:
    f=f'../overlap/results/bed_shared_all6_{nm}.bed.gz'
    b=pd.read_csv(f,sep='\t',header=None)
    tot=0; mine=0; inter=0
    for c in CH:
        m=SETS[f'shared_all6_ghost_{nm}'](c)
        pm=np.zeros(len(m),bool)
        for _,r in b[b[0]==c].iterrows(): pm[int(r[1])//1000:int(r[2])//1000]=True
        tot+=pm.sum(); mine+=m.sum(); inter+=(pm&m).sum()
    prev[nm]=dict(prev_bins=int(tot),recomputed_bins=int(mine),common_bins=int(inter))
print('prev bed comparison',prev)
# genome coverage of sets
callbp=sum(int(call[c].sum()) for c in CH)*1000
setbp={s:int(sum(int(SETS[s](c).sum()) for c in CH))*1000 for s in SETS}
print('callable',callbp); print(setbp)

cat=pd.read_csv('catalog203.tsv',sep='\t')
def bin_range(s,e):
    return int(s//1000), int(np.ceil(e/1000))
def frac_bins(mask, s, e, callable_only=None):
    b0,b1=bin_range(s,e)
    m=mask[b0:b1]
    if callable_only is not None:
        cc=callable_only[b0:b1]
        return (int((m&cc).sum()), int(cc.sum()), b1-b0)
    return int(m.sum()), b1-b0
rows=[]
for _,r in cat.iterrows():
    c='chr'+str(r.ch); s=int(r.b38); e=int(r.e38)
    o=dict(id=r.id,cat=r["cat"],chrom=c,hg19_start=int(r.pos0),hg19_end=int(r.pos1),hg38_start=s,hg38_end=e,d_blk_ord=r.d_blk_ord,len_bp=e-s)
    b0,b1=bin_range(s,e); nb=b1-b0
    o['callable_frac']=round(float(call[c][b0:b1].mean()),3)
    for sn,fn in SETS.items():
        m=fn(c); o[sn+'_frac']=round(float(m[b0:b1].mean()),4)
    # haplotype-level per pop
    for k in POPS:
        for lab in ['Ghost','NEA','DEN']:
            segs=D[k][(D[k].chrom==c)&(D[k].assign_label==lab)&(D[k].end>s)&(D[k].start<e)]
            o[f'{k}_{lab}_haps_overlap']=int(segs.ID.nunique())
            # haplotypes whose segments cover >=50% of the stretch
            cov=collections.Counter()
            for _,g in segs.iterrows():
                cov[g.ID]+=max(0,min(e,g.end)-max(s,g.start))
            o[f'{k}_{lab}_haps_cov50']=int(sum(1 for v in cov.values() if v>=0.5*(e-s)))
        f=fg(c,k)[b0:b1]; o[f'{k}_ghost_meanfreq']=round(float(f.mean()),4)
        anylab=sum(cnt[(c,k,l)] for l in ['Ghost','NEA','DEN'])[b0:b1]/NH[k]; o[f'{k}_anylabelafr_meanfreq']=round(float(anylab.mean()),4)
    # union across pops of ghost-labelled segments, bp coverage of stretch
    for lab in ['Ghost','NEA','DEN']:
        iv=[]
        for k in POPS:
            segs=D[k][(D[k].chrom==c)&(D[k].assign_label==lab)&(D[k].end>s)&(D[k].start<e)]
            iv+= [(max(s,a),min(e,b)) for a,b in zip(segs.start,segs.end)]
        iv.sort(); cov=0; cs=ce=None
        for a,b in iv:
            if cs is None: cs,ce=a,b
            elif a<=ce: ce=max(ce,b)
            else: cov+=ce-cs; cs,ce=a,b
        if cs is not None: cov+=ce-cs
        o[f'union_allpops_{lab}_bp']=int(cov)
    iv=[]
    segs=D['wafr'][(D['wafr'].chrom==c)&(D['wafr'].assign_label=='Ghost')&(D['wafr'].end>s)&(D['wafr'].start<e)]
    iv=sorted((max(s,a),min(e,b)) for a,b in zip(segs.start,segs.end)); cov=0; cs=ce=None
    for a,b in iv:
        if cs is None: cs,ce=a,b
        elif a<=ce: ce=max(ce,b)
        else: cov+=ce-cs; cs,ce=a,b
    if cs is not None: cov+=ce-cs
    o['union_wafr_Ghost_bp']=int(cov)
    rows.append(o)
R=pd.DataFrame(rows)
R.to_csv('results/catalog203_trace_overlap.tsv',sep='\t',index=False)
json.dump(dict(prev_bed_comparison=prev,callable_bp=callbp,set_bp=setbp,n_haplotypes=NH),open('results/sets_check.json','w'),indent=1)
print(R.groupby('cat').callable_frac.min())
