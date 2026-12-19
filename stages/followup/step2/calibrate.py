
import json, numpy as np
R = json.load(open('/workspace/ghost-dna/followup/step2/results/step2_sim_tracts.json'))
def ex(v, thr=50000):
    v = np.asarray(v); v = v[v >= thr]; return (v - thr).mean() if len(v) else np.nan, len(v)
out = {}
for sc, d in R['res'].items():
    row = {}
    for thr in (50000, 75000, 100000):
        gy, ny = ex(d['ghost_all']['YRI'], thr); gc, nc = ex(d['ghost_all']['CEU'] + d['ghost_all']['CHB'], thr)
        nea, nn = ex(d['nea']['CEU'] + d['nea']['CHB'], thr)
        row[thr // 1000] = dict(ghost_YRI_kb=round(gy / 1e3, 2), ghost_nonAfr_kb=round(gc / 1e3, 2), ratio_YRI_nonAfr=round(gy / gc, 3),
                                NEA_over_ghost_nonAfr=round(nea / gc, 3), nYRI=ny, nNon=nc)
    # bootstrap ratio CI at 50 kb by resampling tracts (approx)
    rng = np.random.default_rng(0)
    y = np.asarray(d['ghost_all']['YRI']); y = y[y >= 5e4] - 5e4
    c = np.asarray(d['ghost_all']['CEU'] + d['ghost_all']['CHB']); c = c[c >= 5e4] - 5e4
    b = [rng.choice(y, len(y)).mean() / rng.choice(c, len(c)).mean() for _ in range(300)]
    row['ratio_ci95_50kb'] = np.percentile(b, [2.5, 97.5]).round(3).tolist()
    out[sc] = row
    print(sc, json.dumps(row))
json.dump(out, open('/workspace/ghost-dna/followup/step2/results/step2_calibration.json', 'w'), indent=1)
