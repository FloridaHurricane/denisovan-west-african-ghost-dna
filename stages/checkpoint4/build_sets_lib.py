import numpy as np
def merge(iv,gap=0):
    iv=sorted(iv,key=lambda t:(int(t[0][3:]),t[1])); m=[]
    for c,s,e in iv:
        if m and m[-1][0]==c and s<=m[-1][2]+gap: m[-1][2]=max(m[-1][2],e)
        else: m.append([c,s,e])
    return m
def bp(m): return sum(e-s for c,s,e in m)
def to_mask(m):
    d={}
    for c,s,e in m: d.setdefault(c,[]).append((s,e))
    return {c:np.array(v) for c,v in d.items()}
def intersect(a,b):
    out=[]; bd={}
    for c,s,e in b: bd.setdefault(c,[]).append((s,e))
    for c,s,e in a:
        for s2,e2 in bd.get(c,[]):
            if s2<e and e2>s: out.append([c,max(s,s2),min(e,e2)])
    return merge(out)
def subtract(a,b):
    bd={}
    for c,s,e in b: bd.setdefault(c,[]).append((s,e))
    out=[]
    for c,s,e in a:
        cur=[(s,e)]
        for s2,e2 in bd.get(c,[]):
            nxt=[]
            for x,y in cur:
                if s2>=y or e2<=x: nxt.append((x,y)); continue
                if x<s2: nxt.append((x,s2))
                if e2<y: nxt.append((e2,y))
            cur=nxt
        out+= [[c,x,y] for x,y in cur if y>x]
    return merge(out)
