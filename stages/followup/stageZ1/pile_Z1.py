import sys, json, os, time, collections
sys.path.insert(0,'.')
from lib_Z1 import log, total
import pysam
sites=json.load(open('results/D_sites_hg19_hg38.json'))
B="https://ftp.sra.ebi.ac.uk/vol1/run/"
S={
 "baa001-dr":("Ballito Bay A (boy)","South Africa",1888,"ERR212/ERR2126376/baa001-dr_90perc_libr_160609.merge.hs37d5.fa.bam",8971448,"PRJEB22660/ERR2126376","Schlebusch 2017 Science doi:10.1126/science.aao6266"),
 "bab001-dr":("Ballito Bay B","South Africa",2037,"ERR212/ERR2126377/bab001-dr_90perc_libr_160427.merge.hs37d5.fa.bam",7744864,"PRJEB22660/ERR2126377","Schlebusch 2017 Science doi:10.1126/science.aao6266"),
 "ela001-dr":("Eland Cave","South Africa",491,"ERR212/ERR2126381/ela001-dr_90perc_libr_160426.merge.hs37d5.fa.bam",8903168,"PRJEB22660/ERR2126381","Schlebusch 2017 Science doi:10.1126/science.aao6266"),
 "new001-dr":("Newcastle","South Africa",435,"ERR212/ERR2126383/new001-dr_90perc_libr_160610.merge.hs37d5.fa.bam",8891496,"PRJEB22660/ERR2126383","Schlebusch 2017 Science doi:10.1126/science.aao6266"),
 "mfo001-dr":("Mfongosi","South Africa",390,"ERR212/ERR2126382/mfo001-dr_90perc_libr_160427.merge.hs37d5.fa.bam",8866784,"PRJEB22660/ERR2126382","Schlebusch 2017 Science doi:10.1126/science.aao6266"),
 "vaa001":("Vaalkrans Shelter (hair)","South Africa",None,"ERR450/ERR4507348/vaa001_90perc_libr_180704.merge.hs37d5.fa.bam",7596056,"PRJEB40005/ERR4507348","Schlebusch et al. 2021 (Vaalkrans; PRJEB40005)"),
}
which=sys.argv[1:] or list(S)
os.makedirs('results/reads',exist_ok=True)
for key in which:
    nm,loc,age,path,bai,acc,cit=S[key]; url=B+path
    t0=time.time()
    try:
        af=pysam.AlignmentFile(url,"rb",index_filename=url+".bai")
    except Exception as e:
        print(key,"OPEN FAIL",str(e)[:150]); continue
    log("bai_%s"%key,bai)
    contig="10"; lo=min(s['hg19'] for s in sites)-1; hi=max(s['hg19'] for s in sites)
    d19={s['hg19']:s for s in sites}; obs={}; nreads=0; vo0=None; vo1=None
    # coverage over window (flank + tract), count reads
    for rd in af.fetch(contig,lo-200,hi+200):
        nreads+=1; v=af.tell()
        if vo0 is None: vo0=v
        vo1=v
    est=((vo1>>16)-(vo0>>16)+2*70000) if vo0 is not None else 0
    log("bam_%s_slice_est"%key,est+30000)
    for col in af.pileup(contig,lo,hi,truncate=True,min_base_quality=20,min_mapping_quality=20,stepper="all",max_depth=2000):
        p=col.reference_pos+1
        if p not in d19: continue
        s=d19[p]; c=collections.Counter()
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None: continue
            c[pr.alignment.query_sequence[pr.query_position].upper()]+=1
        obs[p]={"D":c.get(s['Dallele'],0),"O":c.get(s['other'],0),"X":sum(v for k,v in c.items() if k not in (s['Dallele'],s['other']))}
    af.close()
    json.dump({"key":key,"name":nm,"loc":loc,"age":age,"acc":acc,"cit":cit,"reads_in_window":nreads,"obs":obs},open('results/reads/%s.json'%key,'w'))
    tD=sum(o['D'] for o in obs.values()); tO=sum(o['O'] for o in obs.values())
    print(key,nm,"reads in window",nreads,"sites covered",sum(1 for o in obs.values() if o['D']+o['O']>0),"D",tD,"other",tO,"%.0fs"%(time.time()-t0),"est bytes so far",total())
