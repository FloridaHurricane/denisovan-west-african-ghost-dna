import json, sys
sys.path.insert(0,'.')
from score_lib import *
for fn in sys.argv[1:]:
    D=json.load(open(fn)); v=D[list(D)[0]]; rr=v['reps']
    s=s5.summarize([prep(r) for r in rr],'M'); e=s['per_genome_2.8Gb_reweighted']; se=s['per_genome_se']
    Ld,Ad,_=tract_clusters(rr,True); La,Aa,_=tract_clusters(rr,False)
    print(fn, len(rr), e['ge_den'], se['ge_den'], e['ge_den_f1015'], e['ge_all'], desc(Ld,Ad), desc(La,Aa))
