# Hypothesis 2 (UNTESTED): ancient-DNA check with Ballito Bay A (and an Iron Age farmer control).
# Shared helpers: http range fetch with byte log, BGZF, BAI/TBI parsing. Helpers adapted from ../checkpoint4/fetch4.py.
import struct, zlib, subprocess, time, json, os
A="/workspace/ghost-dna/ancient/"; SC=A+"scratch/"
ENA="https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/"
BAMS={"baa001-dr":ENA+"ERR2126376/baa001-dr_90perc_libr_160609.merge.hs37d5.fa.bam",
      "mfo001-dr":ENA+"ERR2126382/mfo001-dr_90perc_libr_160427.merge.hs37d5.fa.bam"}
SITES="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz"
def http(url,a=None,b=None,log=None):
    for attempt in range(3):
        cmd=["curl","-sSL","-f","-m","600",url]
        if a is not None: cmd[1:1]=["-r","%d-%d"%(a,b)]
        p=subprocess.run(cmd,capture_output=True)
        if p.returncode==0:
            if log is not None:
                with open(log,"a") as f: f.write("%d\n"%len(p.stdout))
            return p.stdout
        time.sleep(5*(attempt+1))
    raise RuntimeError("fetch failed 3x: %s %s"%(url,p.stderr[:200]))
def bgzf_iter(buf):
    i=0;n=len(buf)
    while i+18<=n:
        if buf[i:i+4]!=b"\x1f\x8b\x08\x04": raise RuntimeError("bad bgzf magic")
        xlen=struct.unpack("<H",buf[i+10:i+12])[0]; bs=struct.unpack("<H",buf[i+16:i+18])[0]+1
        if i+bs>n: return
        yield i,bs,zlib.decompress(buf[i+12+xlen:i+bs-8],-15)
        i+=bs
def reg2bins(beg,end):
    end-=1; bins=[0]
    for s,t in ((26,1),(23,9),(20,73),(17,585),(14,4681)):
        bins+=list(range(t+(beg>>s),t+(end>>s)+1))
    return bins
def parse_bai(d):
    assert d[:4]==b"BAI\x01"
    n_ref=struct.unpack("<i",d[4:8])[0]; p=8; refs=[]
    for r in range(n_ref):
        nb=struct.unpack("<i",d[p:p+4])[0]; p+=4; bins={}
        for _ in range(nb):
            b,nc=struct.unpack("<Ii",d[p:p+8]); p+=8
            bins[b]=[struct.unpack("<QQ",d[p+16*k:p+16*k+16]) for k in range(nc)]; p+=16*nc
        ni=struct.unpack("<i",d[p:p+4])[0]; p+=4
        lin=struct.unpack("<%dQ"%ni,d[p:p+8*ni]); p+=8*ni
        refs.append((bins,lin))
    return refs
def parse_tbi(d):
    import gzip; d=gzip.decompress(d) if d[:2]==b"\x1f\x8b" else d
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
def chunks_for(bins,lin,beg,end):
    # standard index query: (start,end) virtual offsets of chunks overlapping [beg,end), filtered by linear index
    minoff=lin[min(beg>>14,len(lin)-1)] if lin else 0
    cs=[c for b in reg2bins(beg,end) for c in bins.get(b,[]) if c[1]>minoff]
    if not cs: return []
    cs.sort(); out=[list(cs[0])]
    for a,b in cs[1:]:
        if (a>>16)<=(out[-1][1]>>16)+65536: out[-1][1]=max(out[-1][1],b)
        else: out.append([a,b])
    return [(max(a,minoff),b) for a,b in out]
def merged_regions(sets):
    # union of all set intervals, hg19, chr names without 'chr'; merge gaps < 2 kb
    iv={}
    for k,L in sets.items():
        for c,a,b in L: iv.setdefault(c.replace("chr",""),[]).append((a,b))
    out=[]
    for c in sorted(iv,key=lambda x:int(x) if x.isdigit() else 99):
        L=sorted(iv[c]); cur=list(L[0])
        for a,b in L[1:]:
            if a<=cur[1]+2000: cur[1]=max(cur[1],b)
            else: out.append((c,cur[0],cur[1])); cur=[a,b]
        out.append((c,cur[0],cur[1]))
    return out
