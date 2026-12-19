# Stage 2 extra streaming (<1 GB): ~20 Mb of D&S YRI windows with archaic frequency 5-10% that were not yet covered. UNTESTED-HYPOTHESIS WORK.
import json, random, sys
sys.path.insert(0,"/workspace/ghost-dna/checkpoint4")
import build_sets_lib as L, pandas as pd
C="/workspace/ghost-dna/checkpoint4/"
V=json.load(open(C+"variants_hg19.json")); cov=V["COV"]; S=V["S_any"]
w=pd.read_csv("/workspace/ghost-dna/subtract/ds_windows_hg19_hg38.tsv.gz",sep="\t",usecols=["c","s","e","fs_YRI"]); w=w[(w.fs_YRI>=0.05)&(w.fs_YRI<0.10)]
band=L.merge([[c,s,e] for c,s,e in w[["c","s","e"]].itertuples(index=False)])
band=L.subtract(L.subtract(band,cov),S)
pieces=[(c,s,min(e,s+50000)) for c,s,e in band for s in range(s,e,50000)]
random.Random(7).shuffle(pieces); sel=pieces[:int(sys.argv[1])]
m=L.merge([list(x) for x in sel],gap=0)
jobs=[[c[3:],s,e] for c,s,e in m]
json.dump(jobs,open(C+"jobs.json","w")); json.dump([list(x) for x in m],open(C+"band_5_10_extra.json","w"))
print("band uncovered Mb",L.bp(band)/1e6,"selected Mb",L.bp(m)/1e6,"jobs",len(jobs))
