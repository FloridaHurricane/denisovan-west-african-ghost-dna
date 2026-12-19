# Stream (HTTP range requests only) 1000G phase-3 v5c sites + Ballito Bay A / Iron Age BAM reads at the checkpoint-4 segment sets,
# and pile up reads at candidate transversion SNPs. UNTESTED-HYPOTHESIS WORK. Output: scratch/reg/<region>.npz (resume-safe).
import sys,json,os,bisect,struct,zlib,time
sys.path.insert(0,"/workspace/ghost-dna/ancient"); from common import *
import numpy as np
from multiprocessing import Pool
LOG=SC+"bytes.log"; MAXB=6.6e9
os.makedirs(SC+"reg",exist_ok=True)
sets=json.load(open("/workspace/ghost-dna/checkpoint4/sets_hg19.json")); regs=merged_regions(sets)
TV={frozenset("AC"),frozenset("AG"),frozenset("CT"),frozenset("GT")}  # placeholder, replaced below
TRANSITIONS={frozenset("AG"),frozenset("CT")}
BIDX={b:i for i,b in enumerate("ACGT")}
SEQ="=ACMGRSVTWYHKDBN"
def total_bytes():
    try: return sum(int(l) for l in open(LOG))
    except FileNotFoundError: return 0
def fetch_until(url,v0,stop_fn,log,est=None):
    a=v0>>16; texts=[]; first=True; nxt=a; step=max(262144,(est-a+131072) if est else 0); loops=0
    while True:
        loops+=1
        buf=http(url,nxt,nxt+step-1,log); cons=0; eof=False
        for i,bs,dd in bgzf_iter(buf):
            cons=i+bs
            if len(dd)==0: eof=True; break
            if first: dd=dd[v0&0xffff:]; first=False
            texts.append(dd)
        if eof or cons==0 or len(buf)<step: break
        if stop_fn(b"".join(texts)): break
        if loops>=200: raise RuntimeError("too many extensions")
        nxt+=cons; step=min(max(step,262144)*2,8388608) if loops>1 else 262144
    return b"".join(texts)
def vcf_stop(end):
    def f(txt):
        k=txt.rfind(b"\n"); j=txt.rfind(b"\n",0,k)
        try: return int(txt[j+1:k].split(b"\t",2)[1])>end
        except: return False
    return f
def bam_last_pos(txt):
    # walk records to find last complete record's pos (refID,pos)
    p=0;n=len(txt);last=(-1,-1)
    while p+8<=n:
        bs=struct.unpack_from("<i",txt,p)[0]
        if p+4+bs>n: break
        last=struct.unpack_from("<ii",txt,p+4); p+=4+bs
    return last
def bam_stop(ref,end):
    def f(txt):
        r,pos=bam_last_pos(txt); return r!=ref or pos>end
    return f
def info(f7,key):
    i=f7.find(b";"+key+b"=")
    if i<0:
        if f7.startswith(key+b"="): i=-1
        else: return None
    s=f7[i+len(key)+2:]; e=s.find(b";")
    return s[:e] if e>=0 else s
_IDX={}
def idx(key,fn,parser):
    if key not in _IDX: _IDX[key]=parser(open(fn,'rb').read())
    return _IDX[key]
def worker(r):
    c,beg,end=r; fn=SC+"reg/%s_%d_%d.npz"%(c,beg,end)
    if os.path.exists(fn): return "exists"
    if total_bytes()>MAXB: return "budget"
    trefs=idx("sites",SC+"sites.tbi",parse_tbi)
    cs=chunks_for(*trefs[c],beg,end)
    if not cs: np.savez(fn,pos=np.zeros(0,int)); return "nosites"
    lin=trefs[c][1]; txt=fetch_until(SITES,min(x for x,y in cs),vcf_stop(end),LOG,est=lin[min((end>>14)+1,len(lin)-1)]>>16)
    P=[];DER=[];ANC=[];F={k:[] for k in ("AFR","EUR","EAS","SAS","AMR")}
    for l in txt.split(b"\n"):
        f=l.split(b"\t",8)
        if len(f)<8: continue
        try: p=int(f[1])
        except: continue
        if p<=beg: continue
        if p>end: break
        ref,alt=f[3].decode(),f[4].decode()
        if len(ref)!=1 or len(alt)!=1 or ref not in BIDX or alt not in BIDX: continue
        if frozenset(ref+alt) in TRANSITIONS: continue   # transversions only (ancient-DNA damage)
        if b"VT=SNP" not in f[7]: continue
        aa=info(f[7],b"AA")
        if aa is None: continue
        aa=aa.split(b"|")[0].decode().upper()
        if aa==ref: der,anc,flip=alt,ref,False
        elif aa==alt: der,anc,flip=ref,alt,True
        else: continue
        ok=True; fr={}
        for k in F:
            v=info(f[7],(k+"_AF").encode())
            if v is None: ok=False; break
            x=float(v.split(b",")[0]); fr[k]=1-x if flip else x
        if not ok: continue
        if not (0.0 < fr["AFR"] < 1.0): continue
        P.append(p-1); DER.append(BIDX[der]); ANC.append(BIDX[anc])
        for k in F: F[k].append(fr[k])
    P=np.array(P,dtype=np.int64)
    out=dict(pos=P,der=np.array(DER,np.int8),anc=np.array(ANC,np.int8),**{k:np.array(v,np.float32) for k,v in F.items()})
    if len(P)==0: np.savez(fn,**out); return "nosites"
    ri=int(c)-1; Ps=P.tolist()
    for name,url in BAMS.items():
        brefs=idx(name,SC+name+".bai",parse_bai)
        counts=np.zeros((len(P),4),np.int32)
        bcs=chunks_for(*brefs[ri],beg,end)
        if bcs:
            lin=brefs[ri][1]; txt=fetch_until(url,min(x for x,y in bcs),bam_stop(ri,end),LOG,est=lin[min((end>>14)+1,len(lin)-1)]>>16)
            p=0;n=len(txt)
            while p+8<=n:
                bs=struct.unpack_from("<i",txt,p)[0]
                if p+4+bs>n: break
                refID,pos,lrn,mapq,_bin,ncig,flag,lseq=struct.unpack_from("<iiBBHHHi",txt,p+4)
                rec=p+4; p+=4+bs
                if refID!=ri or pos>end: break
                if flag & 0xF04 or mapq<30: continue
                k=bisect.bisect_left(Ps,pos)
                if k>=len(Ps) or Ps[k]>pos+lseq+60: continue
                q=rec+32+lrn
                cig=struct.unpack_from("<%dI"%ncig,txt,q); q+=4*ncig
                seqo=q; qualo=q+(lseq+1)//2
                rpos=pos; qpos=0
                for cv in cig:
                    op=cv&15; L=cv>>4
                    if op in (0,7,8):
                        kk=bisect.bisect_left(Ps,rpos)
                        while kk<len(Ps) and Ps[kk]<rpos+L:
                            qi=qpos+(Ps[kk]-rpos)
                            if txt[qualo+qi]>=30:
                                bb=txt[seqo+(qi>>1)]; code=(bb>>4) if (qi&1)==0 else (bb&15)
                                base=SEQ[code]
                                if base in BIDX: counts[kk,BIDX[base]]+=1
                            kk+=1
                        rpos+=L; qpos+=L
                    elif op in (2,3): rpos+=L
                    elif op in (1,4): qpos+=L
        out["n_"+name.replace("-","_")]=counts
    np.savez(fn,**out); return "ok %d"%len(P)
if __name__=="__main__":
    t0=time.time(); done=0
    import random; todo=[r for r in regs if not os.path.exists(SC+'reg/%s_%d_%d.npz'%r)]; random.Random(7).shuffle(todo)  # random order so a budget stop leaves a random subset
    print('todo',len(todo),flush=True)
    with Pool(12) as pool:
        for i,res in enumerate(pool.imap_unordered(worker,todo)):
            done+=1
            if res=="budget": print("BUDGET STOP",flush=True)
            if done%50==0: print(time.strftime("%H:%M:%S"),done,"/",len(regs),"GB",round(total_bytes()/1e9,3),flush=True)
    print("DONE",len(regs),"GB",round(total_bytes()/1e9,3),"min",round((time.time()-t0)/60,1),flush=True)
