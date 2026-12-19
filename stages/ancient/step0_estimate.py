import sys,json,os; sys.path.insert(0,"/workspace/ghost-dna/ancient"); from common import *
sets=json.load(open("/workspace/ghost-dna/checkpoint4/sets_hg19.json"))
regs=merged_regions(sets); print("regions",len(regs),"Mb",sum(b-a for c,a,b in regs)/1e6)
for k,L in sets.items(): print(k,len(L),round(sum(b-a for c,a,b in L)/1e6,1),"Mb")
LOG=SC+"bytes.log"; tot={}
for name,url in BAMS.items():
    fn=SC+name+".bai"
    if not os.path.exists(fn): open(fn,"wb").write(http(url+".bai",log=LOG))
    refs=parse_bai(open(fn,"rb").read()); s=0
    for c,a,b in regs:
        ri=int(c)-1
        for x,y in chunks_for(*refs[ri],a,b): s+=(y>>16)-(x>>16)+65536
    tot[name]=s; print(name,"est GB",s/1e9)
fn=SC+"sites.tbi"
if not os.path.exists(fn): open(fn,"wb").write(http(SITES+".tbi",log=LOG))
refs=parse_tbi(open(fn,"rb").read()); s=0
for c,a,b in regs:
    for x,y in chunks_for(*refs[c],a,b): s+=(y>>16)-(x>>16)+65536
tot["sites"]=s; print("sites est GB",s/1e9)
print("index bytes",sum(int(l) for l in open(LOG)))
json.dump(tot,open(A+"step0_estimate.json","w"),indent=1)
