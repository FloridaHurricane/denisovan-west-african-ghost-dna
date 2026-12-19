# Stream random 1-Mb hg19 regions: 1000G phase 3 genotypes (tabix) + archaic genotypes at variable sites (Skov/Moorjani lab BCF, CSI index).
# Writes per-region compact arrays. All HTTP bytes counted. UNTESTED-HYPOTHESIS reproduction (checkpoint 2).
import numpy as np, gzip, zlib, struct, subprocess, json, os, sys, time, random
from multiprocessing import Pool
R="/workspace/ghost-dna/reproduce/"; SC=R+"scratch/"; os.makedirs(SC+"reg",exist_ok=True)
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
SAMPLES=None
def worker(args):
    ch,beg,end,popcols,tbi_path,vtbi_path=args
    fn=SC+"reg/%s_%d.npz"%(ch,beg)
    if os.path.exists(fn): return (fn,0,"exists")
    log=[]
    # --- 1000G: exact byte range from tbi bins + linear index
    refs=parse_tbi(open(tbi_path,"rb").read()); bins,lin=refs[ch]
    minoff=lin[min(beg>>14,len(lin)-1)]
    ch_=[c for b in reg2bins(beg,end,14,5) for c in bins.get(b,[]) if c[1]>minoff]
    if not ch_: return (fn,0,"no-1000G-data")
    v0=max(min(c[0] for c in ch_),minoff)
    ei=min((end>>14)+1,len(lin)-1); vend=lin[ei] if ei<len(lin) else max(c[1] for c in ch_)
    a=v0>>16; b=(vend>>16)+70000
    buf=http(KG%ch,a,b,log)
    out=[]; first=True
    for o,dd in bgzf_iter(buf):
        if first: dd=dd[v0&0xffff:]; first=False
        out.append(dd)
    txt=b"".join(out)
    lines=txt.split(b"\n")
    pos=[];aa_=[];ref_=[];alt_=[];hc=[];G=[]
    nsamp=None
    for l in lines[:-1]:
        f=l.split(b"\t",9)
        if len(f)<10: continue
        p=int(f[1])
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
    if not pos: return (fn,sum(log),"no-snps")
    G=np.vstack(G); h0=G[:,0::4]-48; h1=G[:,2::4]-48   # allele index per haplotype
    alt_count=h0.astype(np.int16)+h1
    pos=np.array(pos); aa=np.array([x.decode() for x in aa_]); ref=np.array([x.decode() for x in ref_]); alt=np.array([x.decode() for x in alt_])
    alt_is_der=np.array([x.upper()==y for x,y in zip(aa,alt)])
    hiconf=np.array([x.isupper() for x in aa])
    dc={}
    for pop,cols in popcols.items():
        ac=alt_count[:,cols].sum(1)
        dc[pop]=np.where(alt_is_der,ac,2*len(cols)-ac).astype(np.int16)
    # --- Vindija (EVA snpAD, mq25+mapab100) via tabix, same exact-range logic
    der=np.array([ (b if a.upper()==r else r) for a,r,b in zip(aa,ref,alt)])
    A=np.full((len(pos),1),-1,dtype=np.int8)
    vrefs=parse_tbi(open(vtbi_path,"rb").read())
    if ch in vrefs:
        vb,vl=vrefs[ch]
        mo=vl[min(beg>>14,len(vl)-1)] if vl else 0
        cc=[c for bb in reg2bins(beg,end,14,5) for c in vb.get(bb,[]) if c[1]>mo]
        if cc:
            v0=max(min(c[0] for c in cc),mo)
            ei=min((end>>14)+1,len(vl)-1); ve=vl[ei] if ei<len(vl) else max(c[1] for c in cc)
            if ve<=v0: ve=max(c[1] for c in cc)
            buf=http(VIN%ch,v0>>16,(ve>>16)+70000,log)
            out=[]; first=True
            for o,dd in bgzf_iter(buf):
                if first: dd=dd[v0&0xffff:]; first=False
                out.append(dd)
            idx={int(p):j for j,p in enumerate(pos)}
            for l in b"".join(out).split(b"\n")[:-1]:
                f=l.split(b"\t",10)
                if len(f)<10: continue
                p=int(f[1])
                if p>end: break
                j=idx.get(p)
                if j is None: continue
                gt=f[9].split(b":",1)[0].decode()
                if "." in gt: continue
                als=[f[3].decode()]+([x for x in f[4].decode().split(",") if x!="."])
                try: g=[als[int(x)] for x in gt.replace("|","/").split("/")]
                except: continue
                A[j,0]=(g[0]==der[j])+(g[1]==der[j])
    np.savez_compressed(fn,pos=pos,hiconf=hiconf,arch=A,arch_names=np.array(["Vindija"]),
        **{"dc_"+k:v for k,v in dc.items()},ref=ref,der=der)
    return (fn,sum(log),"ok %d snps, %d with archaic"%(len(pos),int((A[:,0]>=0).sum())))
if __name__=="__main__":
    import pandas as pd
    NREG=int(sys.argv[1]); LIMIT=float(sys.argv[2])*1e6; RLEN=int(sys.argv[3])
    rng=random.Random(20261216)
    hg19={l.split()[0]:int(l.split()[1]) for l in open(SC+"hg19.chrom.sizes") }
    chroms=[str(i) for i in range(1,23)]
    tot=sum(hg19["chr"+c] for c in chroms)
    regs=set()
    while len(regs)<NREG:
        x=rng.randrange(tot); 
        for c in chroms:
            L=hg19["chr"+c]
            if x<L: break
            x-=L
        s=(x//RLEN)*RLEN
        if s+RLEN<=L: regs.add((c,s))
    regs=sorted(regs,key=lambda t:(int(t[0]),t[1]))
    json.dump(regs,open(R+"regions.json","w"))
    panel=pd.read_csv(SC+"panel.txt",sep="\t")
    for l in gzip.open(SC+"kg_head.gz","rt",errors="ignore"):
        if l.startswith("#CHROM"): hdr=l.rstrip().split("\t")[9:]; break
    col={s:j for j,s in enumerate(hdr)}
    popcols={p:[col[s] for s in panel[panel["pop"]==p]["sample"]] for p in ["YRI","MSL","ESN","GWD","CEU","CHB"]}
    json.dump({k:len(v) for k,v in popcols.items()},open(R+"pop_sizes.json","w"))
    BYTES=[]
    # indices and BCF headers per chrom
    os.makedirs(SC+"idx",exist_ok=True)
    for c in sorted(set(r[0] for r in regs),key=int):
        t=SC+"idx/kg%s.tbi"%c
        if not os.path.exists(t): open(t,"wb").write(gzip.decompress(http(KG%c+".tbi",log=BYTES)))
        t=SC+"idx/vin%s.tbi"%c
        if not os.path.exists(t): open(t,"wb").write(gzip.decompress(http(VIN%c+".tbi",log=BYTES)))
    print("index/header bytes %.1f MB"%(sum(BYTES)/1e6),flush=True)
    jobs=[(c,s,s+RLEN,popcols,SC+"idx/kg%s.tbi"%c,SC+"idx/vin%s.tbi"%c) for c,s in regs]
    random.Random(99).shuffle(jobs)
    total=sum(BYTES); done=0
    with Pool(6) as pool:
        for fn,nb,msg in pool.imap_unordered(worker,jobs):
            total+=nb; done+=1
            open(SC+"bytes.log","a").write("%d\t%s\t%s\n"%(nb,os.path.basename(fn),msg))
            print(done,os.path.basename(fn),msg,"MB %.1f"%(total/1e6),flush=True)
            if total>LIMIT: print("BUDGET STOP"); pool.terminate(); break
    print("TOTAL_MB %.2f"%(total/1e6))
