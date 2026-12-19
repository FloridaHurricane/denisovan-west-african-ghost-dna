# Stage T: same cluster-vs-archaic look at the two other TRACE-DEN driver windows (chr1:153.47 Mb, chr10:122.42 Mb; hg19).
import sys, json
sys.path.insert(0, "/workspace/ghost-dna/followup/stageT")
from lib_T import *
out = {}
for nm, ch in (("chr1_153", "1"), ("chr10_122", "10")):
    segs = P["regions"][nm]["segs"]; den = [s for s in segs if s["label"] == "DEN"]
    core = (max(min(s["s19"] for s in den), P["regions"][nm]["segs"][0]["s19"] if False else min(s["s19"] for s in den)), min(s["e19"] for s in den)) if len(den) > 1 else (den[0]["s19"], den[0]["e19"])
    if core[1] - core[0] < 20000: core = (min(s["s19"] for s in den), max(s["e19"] for s in den))
    mid = (core[0] + core[1]) // 2; R = region(nm, core); H = R["H"]; S = H.shape[0]; lab = hap_labels(nm, mid)
    X = H.T.astype(np.float32); D = X @ (1 - X).T + (1 - X) @ X.T; np.fill_diagonal(D, 0)
    Z = linkage(squareform(D.astype(np.float64), checks=False), "average"); cut = 0.0244 * S; cl = fcluster(Z, cut, "distance")
    rows = []
    for c in np.unique(cl):
        m = np.where(cl == c)[0]
        if len(m) < 8: continue
        dd = {}
        for a in ARCH:
            g = R[a]; s = np.where(g >= 0)[0]; f = g[s] / 2.0; dd[a] = float(np.abs(H[s][:, m].astype(np.float32) - f[:, None]).mean() * 1000)
        rows.append(dict(cluster=int(c), n=len(m), sup={k: int(v) for k, v in collections.Counter(hap_sup[m]).items()}, trace={k: int(v) for k, v in collections.Counter(lab[m]).items()}, d_alt=dd["alt"], d_vin=dd["vin"], d_den=dd["den"]))
    rows.sort(key=lambda r: -r["n"])
    dens = [r for r in rows if r["d_den"] < 0.7 * r["d_vin"]]
    # where do TRACE-DEN haps sit
    where = {}
    for i in np.where(lab == "DEN")[0]: where[hap_id[i]] = dict(cluster=int(cl[i]), n_cluster=int((cl == cl[i]).sum()))
    out[nm] = dict(core_hg19=core, nsites=S, arch_called={a: int((R[a] >= 0).sum()) for a in ARCH}, cut=cut, trace_counts=dict(collections.Counter(lab)), clusters=rows, den_closer_clusters=[r["cluster"] for r in dens], trace_den_haps=where)
    print(nm, core, S, "DEN haps", where); [print(" ", r) for r in rows[:7]]
json.dump(out, open(T + "results/stageT_other_loci.json", "w"), indent=1)
