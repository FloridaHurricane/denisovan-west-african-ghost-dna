# Region-streaming of 1000G phase 3 (hg19), Denisovan (tabix) and Altai (no index -> interpolation search on BGZF blocks).
# Every HTTP byte is counted. UNTESTED-HYPOTHESIS heuristic check.
import pandas as pd, numpy as np, gzip, zlib, struct, subprocess, json, os, sys, time
R="/workspace/ghost-dna/rawcheck/"; SC=R+"scratch/"; os.makedirs(SC+"win",exist_ok=True)
LOG=open(SC+"bytes.log","a")
TOTAL=[0]
def http(url,a=None,b=None):
    for attempt in range(3):
        cmd=["curl","-sS","-f","-m","120",url]
        if a is not None: cmd[1:1]=["-r","%d-%d"%(a,b)]
        p=subprocess.run(cmd,capture_output=True)
        if p.returncode==0:
            TOTAL[0]+=len(p.stdout); LOG.write("%d\t%s\t%s-%s\n"%(len(p.stdout),url.split('/')[-1],a,b)); LOG.flush(); return p.stdout
        time.sleep(3*(attempt+1))
    raise RuntimeError("fetch failed twice+: %s %s"%(url,p.stderr[:200]))
_size={}
def fsize(url):
    if url not in _size:
        h=subprocess.run(["curl","-sSI","-m","60",url],capture_output=True,text=True).stdout
        _size[url]=int([l for l in h.splitlines() if l.lower().startswith("content-length")][-1].split(":")[1])
    return _size[url]
def bgzf_blocks(buf,start=0):
    """yield (offset, data) for complete BGZF blocks in buf starting at start"""
    i=start; n=len(buf)
    while i+18<=n:
        if buf[i:i+4]!=b"\x1f\x8b\x08\x04": raise ValueError("not bgzf at %d"%i)
        xlen=struct.unpack("<H",buf[i+10:i+12])[0]
        bsize=struct.unpack("<H",buf[i+16:i+18])[0]+1
        if i+bsize>n: return
        yield i, zlib.decompress(buf[i+12+xlen:i+bsize-8],-15)
        i+=bsize
def find_block(buf):
    j=0
    while True:
        j=buf.find(b"\x1f\x8b\x08\x04",j)
        if j<0 or j+18>len(buf): return -1
        if buf[j+12:j+14]==b"BC": return j
        j+=1
# ---- tabix ----
_tbi={}
def load_tbi(url):
    if url in _tbi: return _tbi[url]
    d=gzip.decompress(http(url+".tbi"))
    assert d[:4]==b"TBI\x01"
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
    _tbi[url]=refs; return refs
def reg2bins(beg,end):
    end-=1; L=[0]
    for sh,off in [(26,1),(23,9),(20,73),(17,585),(14,4681)]:
        L+=list(range(off+(beg>>sh),off+(end>>sh)+1))
    return L
def tabix_start(url,chrom,beg,end):
    bins,lin=load_tbi(url)[chrom]
    minoff=lin[min(beg>>14,len(lin)-1)] if lin else 0
    ch=[c for b in reg2bins(beg,end) for c in bins.get(b,[]) if c[1]>minoff]
    if not ch: return None
    return max(min(c[0] for c in ch),minoff)>>16
def stream_from(url,chrom,start,beg,end,step=262143):
    out=[]; buf=b""; off=start; carry=""; first=True
    while True:
        chunk=http(url,off,min(off+step,fsize(url)-1)); buf+=chunk; off+=len(chunk)
        used=0; pieces=[]
        for o,dd in bgzf_blocks(buf):
            pieces.append(dd); used=o+struct.unpack("<H",buf[o+16:o+18])[0]+1
        buf=buf[used:]
        txt=carry+b"".join(pieces).decode(errors="replace")
        lines=txt.split("\n"); carry=lines.pop()
        if first and start>0 and lines: lines=lines[1:]  # partial first line not possible at block start for tabix, but harmless
        first=False
        for l in lines:
            if not l or l[0]=="#": continue
            f=l.split("\t",2)
            try: pos=int(f[1])
            except: continue
            if pos>end: return out
            if pos>beg and f[0]==chrom: out.append(l)
        if off>=fsize(url): return out
def tabix_lines(url,chrom,beg,end,step=262143):
    a=tabix_start(url,chrom,beg,end)
    if a is None: return []
    return stream_from(url,chrom,a,beg,end,step)
# ---- Altai: interpolation search ----
_anch={}
def probe(url,off):
    buf=http(url,off,min(off+70000,fsize(url)-1))
    j=find_block(buf)
    for o,dd in bgzf_blocks(buf,j):
        t=dd.decode(errors="replace").split("\n")
        if len(t)>2:
            return off+j,int(t[1].split("\t")[1])
    raise ValueError("probe failed")
def scan_lines(url,chrom,beg,end,den_url):
    target=beg-3000
    a=tabix_start(den_url,chrom,target,end) or 0
    ratio=fsize(url)/fsize(den_url); bpp=22.0
    est=int(a*ratio)-60000
    for it in range(8):
        est=max(0,est); o,p=probe(url,est)
        if p>target: est=o-int((p-target)*bpp)-60000; continue
        if target-p>8000: est=o+int((target-p-4000)*bpp); continue
        return stream_from(url,chrom,o,beg,end,step=524287)
    raise RuntimeError("altai search did not converge")
KG="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
DEN="https://cdna.eva.mpg.de/denisova/VCF/hg19_1000g/T_hg19_1000g.%s.mod.vcf.gz"
ALT="https://cdna.eva.mpg.de/neandertal/altai/AltaiNeandertal/VCF/AltaiNea.hg19_1000g.%s.mod.vcf.gz"
def parse_arch(lines,keep):
    res={}
    for l in lines:
        f=l.split("\t")
        pos=int(f[1])
        if pos not in keep: continue
        info=dict(x.split("=",1) for x in f[7].split(";") if "=" in x)
        gt=f[9].split(":")[0]
        if gt in ("./.","."): continue
        try: dp=int(info.get("DP",0)); mq=float(info.get("MQ",0))
        except: continue
        if dp<10 or mq<30: continue
        al=[f[3]]+[a for a in f[4].split(",") if a!="."]
        try: g=[al[int(x)] for x in gt.replace("|","/").split("/")]
        except: continue
        res[pos]="".join(g)
    return res
if __name__=="__main__":
    sel=pd.read_csv(R+"windows_selected.csv")
    panel=pd.read_csv(SC+"panel.txt",sep="\t")
    # D&S per-haplotype carriers for selected windows
    keyset=set(zip(sel.c,sel.s))
    car={}
    ids=None
    for chunk in pd.read_csv("/workspace/ghost-dna/ds2020/afr_archaic_maps_release/YRI.bed.gz",sep="\t",header=None,names=["c","s","e","p","id","m"],chunksize=500000):
        if ids is None: ids=sorted(chunk.id.unique())
        k=chunk[[ (a,b) in keyset for a,b in zip(chunk.c,chunk.s)]]
        for (c,s),g in k.groupby(["c","s"]):
            car[(c,s)]={"p":dict(),"n09":g[g.p>=0.9].id.value_counts().to_dict(),"n9999":g[g.p>=0.9999].id.value_counts().to_dict()}
    json.dump({"ids":ids},open(SC+"ds_ids.json","w"))
    cidx=pd.Series(sel.index[sel.set=="C"][::2]).sample(30,random_state=1).tolist()
    arch_sets=set(sel.index[sel.set.isin(["A","B"])])|set(cidx)
    sel["arch"]=[i in arch_sets for i in sel.index]; sel.to_csv(R+"windows_selected.csv",index=False)
    hdr=None
    for i,r in sel.iterrows():
        if sum(int(x.split("\t")[0]) for x in open(SC+"bytes.log"))>1900e6: print("BUDGET STOP"); break
        fn=SC+"win/%s_%d.npz"%(r.c,r.s)
        if os.path.exists(fn): continue
        ch=r.c[3:]
        url=KG%ch
        lines=tabix_lines(url,ch,int(r.s),int(r.e))
        if hdr is None:
            # sample columns from VCF header (first 400 kB of chr22 already in scratch)
            import gzip as gz
            for l in gz.open(SC+"kg_head.gz","rt",errors="ignore"):
                if l.startswith("#CHROM"): h=l.rstrip().split("\t")[9:]; break
            col={s:j for j,s in enumerate(h)}
            yri=[col[s] for s in ids]; ceu=[col[s] for s in panel[panel["pop"]=="CEU"]["sample"]]; chb=[col[s] for s in panel[panel["pop"]=="CHB"]["sample"]]
            hdr=True
        pos=[];ref=[];alt=[];aa=[];H=[];nceu=[];nchb=[]
        for l in lines:
            f=l.split("\t")
            if len(f[3])!=1 or len(f[4])!=1 or "VT=SNP" not in f[7]: continue
            a=[x for x in f[7].split(";") if x.startswith("AA=")]
            anc=a[0][3:].split("|")[0].upper() if a else "."
            if anc not in (f[3],f[4]): continue
            g=f[9:]
            def haps(cols): return np.array([[int(g[c][0]),int(g[c][2])] for c in cols],dtype=np.int8).ravel()
            hy=haps(yri); he=haps(ceu); hc=haps(chb)
            if anc==f[4]: hy=1-hy; he=1-he; hc=1-hc   # recode 1 = derived
            pos.append(int(f[1])); ref.append(f[3]); alt.append(f[4]); aa.append(anc); H.append(hy); nceu.append(int(he.sum())); nchb.append(int(hc.sum()))
        pos=np.array(pos,dtype=np.int64); H=np.array(H,dtype=np.int8).reshape(len(pos),2*len(yri))
        der=np.array([ (b if a==x else x) for a,x,b in zip(aa,ref,alt)])
        out=dict(pos=pos,H=H,nceu=np.array(nceu),nchb=np.array(nchb),der=der,anc=np.array(aa))
        if r.arch and len(pos)>=100:
            keep=set(pos.tolist())
            out["den"]=json.dumps(parse_arch(tabix_lines(DEN%ch,ch,int(r.s),int(r.e)),keep))
            out["alt"]=json.dumps(parse_arch(scan_lines(ALT%ch,ch,int(r.s),int(r.e),DEN%ch),keep))
        cc=car.get((r.c,r.s),{"n09":{},"n9999":{}})
        out["n09"]=np.array([cc["n09"].get(s,0) for s in ids]); out["n9999"]=np.array([cc["n9999"].get(s,0) for s in ids])
        np.savez_compressed(fn,**out)
        print(r.set,r.c,r.s,"snps",len(pos),"arch" if r.arch else "", "MB so far %.1f"%(TOTAL[0]/1e6),flush=True)
    print("DONE total MB this run %.2f"%(TOTAL[0]/1e6))
