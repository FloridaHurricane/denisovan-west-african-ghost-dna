
# Stage S (UNTESTED HYPOTHESIS): TRACE Denisovan-like (DEN) label background for Africa-private windows.
# Question from stage R: drivers carry Yoruba DEN labels 5/17 (p=0.007 vs random). Do the non-driver private windows (deep windows in general) do the same?
import gzip, json, random, urllib.request, os, bisect, collections, math
B='/workspace/ghost-dna/followup/'; S=B+'stageS/'; os.makedirs(S+'results',exist_ok=True); os.makedirs(S+'scratch',exist_ok=True)
CH=S+'scratch/hg19ToHg38.over.chain.gz'
if not os.path.exists(CH):
    urllib.request.urlretrieve('https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz', CH)
nbytes=os.path.getsize(CH)
# parse chain into per-chrom block lists (hg19 start, hg19 end, hg38 chrom, hg38 start, strand)
blocks=collections.defaultdict(list)
with gzip.open(CH,'rt') as f:
    for line in f:
        p=line.split()
        if not p: continue
        if p[0]=='chain':
            tn,ts=p[2],int(p[5]); qn,qs,qstr,qsize=p[7],int(p[10]),p[9],int(p[8]); t=ts; q=qs
            continue
        sz=int(p[0]); blocks[tn].append((t,t+sz,qn,q,qstr,qsize))
        if len(p)==3: t+=sz+int(p[1]); q+=sz+int(p[2])
for k in blocks: blocks[k].sort()
starts={k:[b[0] for b in v] for k,v in blocks.items()}
def lift(ch,pos):
    c='chr'+ch; v=blocks.get(c)
    if not v: return None
    i=bisect.bisect_right(starts[c],pos)-1
    # chains can overlap; scan a few back
    for j in range(i, max(-1,i-50), -1):
        t0,t1,qn,q0,st,qsz=v[j]
        if t0<=pos<t1:
            off=pos-t0
            return (qn, q0+off) if st=='+' else (qn, qsz-(q0+off)-1)
    return None
def liftwin(ch,s0,L=10000):
    a=lift(ch,s0); b=lift(ch,s0+L-1)
    if not a or not b or a[0]!=b[0] or a[0]!='chr'+ch: return None
    lo,hi=sorted([a[1],b[1]])
    if hi-lo>2*L or hi-lo<L//2: return None
    return (a[0],lo,hi+1)
# TRACE Yoruba (wafr) and LWK (eafr) labelled segments, hg38
def load(pop):
    seg=collections.defaultdict(list); span={}
    with gzip.open('/workspace/ghost-dna/overlap/trace_filtered/trace_t15000_%s.tsv.gz'%pop,'rt') as f:
        next(f)
        for l in f:
            c,s,e,_,_,lab,hap,_=l.rstrip('\n').split('\t'); s=int(s); e=int(e)
            seg[c].append((s,e,lab,hap))
            lo,hi=span.get(c,(s,e)); span[c]=(min(lo,s),max(hi,e))
    return seg,span
W,span=load('wafr'); E,_=load('eafr')
def labels(seg,c,lo,hi):
    out={'DEN':set(),'Ghost':set(),'NEA':set()}
    for s,e,lab,hap in seg.get(c,()):
        if s<hi and e>lo and lab in out: out[lab].add(hap)
    return {k:len(v) for k,v in out.items()}
yri=json.load(open(B+'stageQ/results/stageQ2_perwindow_yri.json'))['windows']
san=json.load(open(B+'stageQ/results/stageQ2_perwindow_san.json'))['windows']
drv=json.load(open(B+'stageR/results/annot_drivers.json'))['windows']
dkey={(w['ch'],w['s0']) for w in drv}
def annotate(ws,tag):
    rows=[]
    for w in ws:
        h=liftwin(w['ch'],w['s0'])
        if not h: rows.append(dict(ch=w['ch'],s0=w['s0'],lifted=False)); continue
        lw=labels(W,*h); le=labels(E,*h)
        rows.append(dict(ch=w['ch'],s0=w['s0'],dxy=w['dxy'],lifted=True,hg38=h,driver=(w['ch'],w['s0']) in dkey,
          wafr=lw,eafr=le,vin=w['vin'],den=w['den']))
    return rows
RY=annotate(yri,'yri'); RS=annotate(san,'san')
# random backgrounds: (a) genome-wide hg38 10-kb windows inside TRACE-labelled span; (b) local: +/-100-500 kb offsets of each private window (hg19, lifted)
random.seed(20261217)
chs=[c for c in span if c[3:].isdigit()]; tot=sum(span[c][1]-span[c][0] for c in chs)
def gw(n):
    out=[]
    for _ in range(n):
        r=random.uniform(0,tot)
        for c in chs:
            L=span[c][1]-span[c][0]
            if r<L: s=int(span[c][0]+r); out.append((c,s,s+10000)); break
            r-=L
    return out
G=[labels(W,*x) for x in gw(5000)]
def local(rows,k=20):
    out=[]
    for r in rows:
        for _ in range(k):
            off=random.choice([-1,1])*random.randint(100000,500000)
            h=liftwin(r['ch'],r['s0']+off)
            if h: out.append(labels(W,*h))
    return out
LY=local(RY)
def frac(lst,lab='DEN'): 
    n=len(lst); k=sum(1 for x in lst if x[lab]>0); return k,n,(k/n if n else float('nan'))
def binom_p(k,n,p):  # P(X>=k)
    return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1))
res={'source_chain':'UCSC hg19ToHg38.over.chain.gz','chain_bytes':nbytes}
lifted=[r for r in RY if r['lifted']]; res['yri_lifted']=f"{len(lifted)}/{len(RY)}"
drvr=[r['wafr'] for r in lifted if r['driver']]; non=[r['wafr'] for r in lifted if not r['driver']]
pg=frac(G)[2]; pl=frac(LY)[2]
res['bg_genomewide']=frac(G); res['bg_local']=frac(LY)
for name,lst in [('drivers',drvr),('nondriver_private',non),('all_private',[r['wafr'] for r in lifted])]:
    k,n,f=frac(lst); res[name]=dict(k=k,n=n,frac=f,p_vs_genomewide=binom_p(k,n,pg),p_vs_local=binom_p(k,n,pl))
# dxy terciles among Yoruba private
ls=sorted(lifted,key=lambda r:r['dxy']); t=len(ls)//3
for i,nm in enumerate(['low','mid','high']):
    part=ls[i*t:(i+1)*t] if i<2 else ls[2*t:]
    k,n,f=frac([r['wafr'] for r in part]); res['dxy_'+nm]=dict(k=k,n=n,frac=f,p_vs_local=binom_p(k,n,pl))
# per-window Vin-Den contribution vs DEN label
def contrib(r):
    v=r['vin']; d=r['den']; return (v[0]-v[1])-(d[0]-d[1])
withD=[contrib(r) for r in lifted if r['wafr']['DEN']>0]; noD=[contrib(r) for r in lifted if r['wafr']['DEN']==0]
res['vin_minus_den_score_mean']=dict(DEN_labelled=sum(withD)/max(1,len(withD)),n1=len(withD),not_labelled=sum(noD)/max(1,len(noD)),n0=len(noD))
# San+Mbuti private windows
sl=[r for r in RS if r['lifted']]; res['san_lifted']=f"{len(sl)}/{len(RS)}"
k,n,f=frac([r['wafr'] for r in sl]); res['san_private']=dict(k=k,n=n,frac=f,p_vs_genomewide=binom_p(k,n,pg),p_vs_local=binom_p(k,n,pl))
# Ghost/NEA labels for comparison
for lab in ['Ghost','NEA']:
    res['label_'+lab]=dict(private=frac([r['wafr'] for r in lifted],lab), genomewide=frac(G,lab), local=frac(LY,lab), drivers=frac(drvr,lab))
# LWK DEN
res['lwk_DEN']=dict(private=frac([r['eafr'] for r in lifted]))
json.dump(dict(res=res,rows_yri=RY,rows_san=RS),open(S+'results/stageS_den_background.json','w'),indent=1,default=str)
print(json.dumps(res,indent=1,default=str))
