# Checkpoint 4 streaming: 1000G phase 3 v5b genotypes (hg19) + Vindija33.19 snpAD (mq25/mapab100) at the union of
# segment sets (TRACE shared, D&S West-African high-frequency windows, TRACE YRI-only, random rest windows).
# Helpers (http/bgzf/tabix parsing) copied unchanged from ../reproduce/fetch_regions.py (checkpoint 2). UNTESTED-HYPOTHESIS WORK.
import numpy as np, gzip, zlib, struct, subprocess, json, os, sys, time, random, pickle
from multiprocessing import Pool
C="/workspace/ghost-dna/checkpoint4/"; SC=C+"scratch/"; os.makedirs(SC+"reg",exist_ok=True)
KG="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
VIN="https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chr%s_mq25_mapab100.vcf.gz"
def http(url,a=None,b=None,log=None):
    for attempt in range(3):
        cmd=["curl","-sSL","-f","-m","300",url]
        if a is not None: cmd[1:1]=["-r","%d-%d"%(a,b)]
        p=subprocess.run(cmd,capture_output=True)
        if p.returncode==0:
            if log is not None: log.append(len(p.stdout))
            return p.stdout
        time.sleep(5*(attempt+1))
    raise RuntimeError("fetch failed 3x: %s %s"%(url,p.stderr[:200]))
def bgzf_iter(buf):
    i=0;n=len(buf)
    while i+18<=n:
        assert buf[i:i+4]==b"\x1f\x8b\x08\x04"
        xlen=struct.unpack("<H",buf[i+10:i+12])[0]; bs=struct.unpack("<H",buf[i+16:i+18])[0]+1
        if i+bs>n: return
        yield i, zlib.decompress(buf[i+12+xlen:i+bs-8],-15)
        i+=bs
def reg2bins(beg,end,min_shift,depth):
    end-=1; bins=[]; s=min_shift+depth*3; t=0
    for l in range(depth+1):
        bins+=list(range(t+(beg>>s),t+(end>>s)+1)); s-=3; t+=1<<(l*3)
    return bins
def parse_tbi(d):
    n_ref=struct.unpack("<i",d[4:8])[0]; l_nm=struct.unpack("<i",d[32:36])[0]
    names=d[36:36+l_nm].split(b"\x00")[:n_ref]; p=36+l_nm; refs={}
    for r in range(n_ref):
        nb=struct.unpack("<i",d[p:p+4])[0]; p+=4; bins={}
        for _ in range(nb):
            b,nc=struct.unpack("<Ii",d[p:p+8]); p+=8
            bins[b]=[struct.unpack("<QQ",d[p+16*k:p+16*k+16]) for k in range(nc)]; p+=16*nc
        ni=struct.unpack("<i",d[p:p+4])[0]; p+=4
        lin=struct.unpack("<%dQ"%ni,d[p:p+8*ni]); p+=8*ni
        refs[names[r].decode()]=(bins,lin)
    return refs
def parse_csi(d):
    ms,depth,laux=struct.unpack("<iii",d[4:16]); p=16+laux
    n_ref=struct.unpack("<i",d[p:p+4])[0]; p+=4; refs=[]
    for r in range(n_ref):
        nb=struct.unpack("<i",d[p:p+4])[0]; p+=4; bins={}
        for _ in range(nb):
            b,lo,nc=struct.unpack("<IQi",d[p:p+16]); p+=16
            bins[b]=(lo,[struct.unpack("<QQ",d[p+16*k:p+16*k+16]) for k in range(nc)]); p+=16*nc
        refs.append(bins)
    return ms,depth,refs

def bgzf_iter2(buf):
    i=0;n=len(buf)
    while i+18<=n:
        if buf[i:i+4]!=b"\x1f\x8b\x08\x04": raise RuntimeError("bad bgzf magic")
        xlen=struct.unpack("<H",buf[i+10:i+12])[0]; bs=struct.unpack("<H",buf[i+16:i+18])[0]+1
        if i+bs>n: return
        yield i,bs,zlib.decompress(buf[i+12+xlen:i+bs-8],-15)
        i+=bs
def last_pos(txt):
    k=txt.rfind(b"\n")
    if k<0: return -1
    j=txt.rfind(b"\n",0,k)
    f=txt[j+1:k].split(b"\t",2)
    try: return int(f[1])
    except: return -1
def fetch_until(url,v0,lin,ei,end,log):
    # Robust range fetch: estimate the end from the first linear-index entry beyond v0 (tabix fills empty windows with
    # repeated offsets, which made a plain lin[ei] estimate collapse), then extend with a doubling step (256 KB, 512 KB, ... max 4 MB) until a record past 'end'.
    a=v0>>16; est=None
    for x in lin[ei:]:
        if (x>>16)>a: est=x>>16; break
    if est is None: est=a+1000000
    est=min(est,a+3000000)
    texts=[]; first=True; nxt=a; target=est+70000; loops=0; step=131072
    while True:
        loops+=1
        buf=http(url,nxt,target,log); cons=0; eof=False
        for i,bs,dd in bgzf_iter2(buf):
            cons=i+bs
            if len(dd)==0: eof=True; break
            if first: dd=dd[v0&0xffff:]; first=False
            texts.append(dd)
        if eof or len(buf)<target-nxt+1 or cons==0: break
        tail=b"".join(texts[-3:])
        if last_pos(tail)>end: break
        if loops>=60: raise RuntimeError("fetch_until: too many extensions")
        step=min(step*2,4194304); nxt=nxt+cons; target=nxt+step
    return b"".join(texts)
def worker(args):
    ch,beg,end,popcols,tbi_path,vtbi_path=args
    fn=SC+"reg/%s_%d_%d.npz"%(ch,beg,end)
    if os.path.exists(fn): return (fn,0,"exists")
    log=[]
    refs=parse_tbi(open(tbi_path,"rb").read()); bins,lin=refs[ch]
    minoff=lin[min(beg>>14,len(lin)-1)]
    ch_=[c for b in reg2bins(beg,end,14,5) for c in bins.get(b,[]) if c[1]>minoff]
    if not ch_: return (fn,0,"no-1000G-data")
    v0=max(min(c[0] for c in ch_),minoff)
    ei=min((end>>14)+1,len(lin)-1)
    txt=fetch_until(KG%ch,v0,lin,ei,end,log)
    lines=txt.split(b"\n")
    pos=[];aa_=[];ref_=[];alt_=[];G=[]; nsamp=None
    for l in lines[:-1]:
        f=l.split(b"\t",9)
        if len(f)<10: continue
        try: p=int(f[1])
        except: continue
        if p<=beg: continue
        if p>end: break
        if len(f[3])!=1 or len(f[4])!=1 or b"VT=SNP" not in f[7]: continue
        ia=f[7].find(b"AA=")
        if ia<0: continue
        aa=f[7][ia+3:ia+4]
        if aa.upper() not in (f[3],f[4]): continue
        g=np.frombuffer(f[9],dtype=np.uint8)
        if nsamp is None: nsamp=(len(g)+1)//4
        if len(g)!=nsamp*4-1: continue
        G.append(g); pos.append(p); aa_.append(aa); ref_.append(f[3]); alt_.append(f[4])
    if not pos:
        np.savez_compressed(fn,pos=np.zeros(0,int)); return (fn,sum(log),"no-snps")
    G=np.vstack(G); h0=G[:,0::4]-48; h1=G[:,2::4]-48
    alt_count=h0.astype(np.int16)+h1
    pos=np.array(pos); aa=np.array([x.decode() for x in aa_]); ref=np.array([x.decode() for x in ref_]); alt=np.array([x.decode() for x in alt_])
    alt_is_der=np.array([x.upper()==y for x,y in zip(aa,alt)]); hiconf=np.array([x.isupper() for x in aa])
    dc={}
    for pop,cols in popcols.items():
        ac=alt_count[:,cols].sum(1); dc[pop]=np.where(alt_is_der,ac,2*len(cols)-ac).astype(np.int16)
    del G,h0,h1,alt_count
    der=np.array([(b if a.upper()==r else r) for a,r,b in zip(aa,ref,alt)])
    A=np.full(len(pos),-1,dtype=np.int8)
    vrefs=parse_tbi(open(vtbi_path,"rb").read())
    if ch in vrefs:
        vb,vl=vrefs[ch]
        mo=vl[min(beg>>14,len(vl)-1)] if vl else 0
        cc=[c for bb in reg2bins(beg,end,14,5) for c in vb.get(bb,[]) if c[1]>mo]
        if cc:
            v0=max(min(c[0] for c in cc),mo)
            ei=min((end>>14)+1,len(vl)-1)
            vtxt=fetch_until(VIN%ch,v0,vl,ei,end,log)
            idx={int(p):j for j,p in enumerate(pos)}
            for l in vtxt.split(b"\n")[:-1]:
                f=l.split(b"\t",10)
                if len(f)<10: continue
                try: p=int(f[1])
                except: continue
                if p>end: break
                j=idx.get(p)
                if j is None: continue
                gt=f[9].split(b":",1)[0].decode()
                if "." in gt: continue
                als=[f[3].decode()]+[x for x in f[4].decode().split(",") if x!="."]
                try: g=[als[int(x)] for x in gt.replace("|","/").split("/")]
                except: continue
                A[j]=(g[0]==der[j])+(g[1]==der[j])
    keep=A>=0   # store only Vindija-called sites (all the CSFS uses)
    np.savez_compressed(fn,pos=pos[keep],hiconf=hiconf[keep],arch=A[keep],**{"dc_"+k:v[keep] for k,v in dc.items()})
    return (fn,sum(log),"ok %d snps, %d with archaic"%(len(pos),int(keep.sum())))
def kg_header():
    b=http(KG%"22",0,400000)
    txt=b"".join(dd for o,dd in bgzf_iter(b))
    for l in txt.split(b"\n"):
        if l.startswith(b"#CHROM"): return l.decode().rstrip().split("\t")[9:]
    raise RuntimeError("no header")
if __name__=="__main__":
    import pandas as pd
    LIMIT=float(sys.argv[1])*1e6
    jobs_iv=json.load(open(C+"jobs.json"))
    panel=pd.read_csv(SC+"panel.txt",sep="\t")
    hdr=kg_header(); col={s:j for j,s in enumerate(hdr)}
    popcols={p:[col[s] for s in panel[panel["pop"]==p]["sample"]] for p in ["YRI","MSL","ESN","GWD","CEU","CHB"]}
    json.dump({k:len(v) for k,v in popcols.items()},open(C+"pop_sizes.json","w"))
    BYTES=[400001]
    os.makedirs(SC+"idx",exist_ok=True)
    for c in sorted(set(j[0] for j in jobs_iv),key=int):
        for tag,U in (("kg",KG),("vin",VIN)):
            t=SC+"idx/%s%s.tbi"%(tag,c)
            if not os.path.exists(t): open(t,"wb").write(gzip.decompress(http(U%c+".tbi",log=BYTES)))
    print("index/header bytes %.1f MB"%(sum(BYTES)/1e6),flush=True)
    jobs=[(c,s,e,popcols,SC+"idx/kg%s.tbi"%c,SC+"idx/vin%s.tbi"%c) for c,s,e in jobs_iv]
    random.Random(99).shuffle(jobs)
    prev=0
    if os.path.exists(C+"bytes.log"): prev=sum(int(l.split("\t")[0]) for l in open(C+"bytes.log"))
    total=prev+sum(BYTES); done=0; t0=time.time()
    open(C+"bytes.log","a").write("%d\tindex_header\t-\n"%sum(BYTES))
    with Pool(int(os.environ.get("NPROC","6"))) as pool:
        for fn,nb,msg in pool.imap_unordered(worker,jobs):
            total+=nb; done+=1
            open(C+"bytes.log","a").write("%d\t%s\t%s\n"%(nb,os.path.basename(fn),msg))
            if done%10==0 or done==len(jobs): print(done,"/",len(jobs),os.path.basename(fn),msg,"MB %.1f"%(total/1e6),"%.0f s"%(time.time()-t0),flush=True)
            if total>LIMIT: print("BUDGET STOP"); pool.terminate(); break
    print("TOTAL_MB %.2f"%(total/1e6))
