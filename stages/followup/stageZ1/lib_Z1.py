import json, os, time
try:
    import requests
except ImportError:
    requests=None
Z="/workspace/ghost-dna/followup/stageZ1/"; LOG=Z+"bytes_Z1.log"
def log(tag,n):
    open(LOG,"a").write("%s\t%d\t%s\n"%(time.strftime("%H:%M:%S"),n,tag))
def total():
    t=0
    for l in open(LOG):
        p=l.split("\t")
        if len(p)>=3:
            try:t+=int(p[1])
            except:pass
    return t
CAP=250e6
def rng(url,a,b,tag):
    if total()>CAP: raise RuntimeError("byte cap")
    r=requests.get(url,headers={"Range":"bytes=%d-%d"%(a,b)},timeout=120)
    if r.status_code not in (200,206): raise RuntimeError("HTTP %d %s"%(r.status_code,url[:80]))
    log(tag,len(r.content)); return r.content
def dv(id):  # resolve dataverse redirect (signed S3 url)
    r=requests.get("https://dataverse.harvard.edu/api/access/datafile/%d"%id,allow_redirects=False,timeout=60)
    return r.headers["location"]
