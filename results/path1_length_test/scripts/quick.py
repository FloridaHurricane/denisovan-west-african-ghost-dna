import json, sys, glob
sys.path.insert(0,'.')
from score_lib import *
for fn in sys.argv[1:]:
    D=json.load(open(fn)); v=D[list(D)[0]]
    s=s5.summarize([prep(r) for r in v['reps']], 'M')
    e=s['per_genome_2.8Gb_reweighted']; se=s['per_genome_se']
    Ld,Ad,_=tract_clusters(v['reps'], True); La,Aa,_=tract_clusters(v['reps'], False)
    print(fn.split('/')[-1], 'n',v['n_reps'],'den %.2f+-%.2f f1015 %.2f all %.1f | denTr n%d med %s | allTr n%d med %s'%(e['ge_den'],se['ge_den'],e['ge_den_f1015'],e['ge_all'],len(Ld), np.median(Ld).round(1) if len(Ld) else None, len(La), np.median(La).round(1) if len(La) else None))
