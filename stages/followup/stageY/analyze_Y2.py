# Stage Y part 2 (UNTESTED-HYPOTHESIS WORK): is chr10 haplotype D a lone outlier? Same haplotype-clustering recipe (Stage T) at all 16 driver loci + 1 extra DEN-labelled locus, using phased 1000G+HGDP haplotypes only.
import json, os, numpy as np, collections
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
Y = "/workspace/ghost-dna/followup/stageY/"; SC = Y + "scratch/"
hs = np.load(Y + "results/hap_scores_chr10D.npz", allow_pickle=True); region = hs["region"]; dataset = hs["dataset"]; pop = hs["pop"]
keep = np.isin(dataset, ["1KG", "HGDP"]); hid = np.where(keep)[0]
reg = region[hid]; pp = pop[hid]; ds = dataset[hid]
G = dict(
  AFR1KG=(ds == "1KG") & (reg == "1KG_AFR"), SanMbuti=(ds == "HGDP") & np.isin(pp, ["San", "Mbuti"]), HGDPAfrica=(ds == "HGDP") & (reg == "AFRICA"),
  EUR=(ds == "1KG") & (reg == "1KG_EUR"), EAS=(ds == "1KG") & (reg == "1KG_EAS"), SAS=(ds == "1KG") & (reg == "1KG_SAS"), AMR1KG=(ds == "1KG") & (reg == "1KG_AMR"),
  Papuan=(ds == "HGDP") & np.isin(pp, ["PapuanSepik", "PapuanHighlands"]), Bougainville=(ds == "HGDP") & (pp == "Bougainville"), MiddleEast=(ds == "HGDP") & (reg == "MIDDLE_EAST"), HGDPOther=(ds == "HGDP") & np.isin(reg, ["EUROPE", "EAST_ASIA", "CENTRAL_SOUTH_ASIA", "AMERICA"]))
G["PanAfrican"] = G["AFR1KG"] | G["SanMbuti"]; G["OutOfAfrica"] = G["EUR"] | G["EAS"] | G["SAS"] | G["Papuan"] | G["Bougainville"]
print({k: int(v.sum()) for k, v in G.items()})
def run(name, lo=None, hi=None):
    z = np.load(SC + "reg/%s.npz" % name); pos = z["pos"]; Hall = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]
    sel = np.ones(len(pos), bool)
    if lo is not None: sel = (pos >= lo) & (pos <= hi)
    H = Hall[sel][:, hid].astype(np.uint8); pos = pos[sel]; cnt = H.sum(1); v = (cnt > 0) & (cnt < H.shape[1]); H = H[v]; pos = pos[v]; S = H.shape[0]
    L = (pos.max() - pos.min()) / 1e3
    # unique haplotypes
    keys = [r.tobytes() for r in np.packbits(H.T, axis=1)]; uniq = {}; ui = []
    for i, k in enumerate(keys):
        if k not in uniq: uniq[k] = len(uniq); ui.append(i)
    inv = np.array([uniq[k] for k in keys]); U = H[:, ui].T.astype(np.float32); w = np.bincount(inv).astype(float)
    D = U @ (1 - U).T + (1 - U) @ U.T; np.fill_diagonal(D, 0)
    Zl = linkage(squareform(D.astype(np.float64), checks=False), "average"); cut = 0.0244 * S; cl_u = fcluster(Zl, cut, "distance"); cl = cl_u[inv]
    rng = np.random.default_rng(1); out = []
    for c in np.unique(cl):
        m = np.where(cl == c)[0]
        if len(m) < 8: continue
        non = np.where(cl != c)[0]; sam = rng.choice(non, min(400, len(non)), replace=False); mem = rng.choice(m, min(100, len(m)), replace=False)
        Xm = H[:, mem].T.astype(np.float32); Xs = H[:, sam].T.astype(np.float32)
        dbet = float((Xm @ (1 - Xs).T + (1 - Xm) @ Xs.T).mean()); dnn = (Xs @ (1 - Xs).T + (1 - Xs) @ Xs.T); dwith = float(dnn.sum() / (len(sam) * (len(sam) - 1)))
        Xm2 = Xm; dmm = float(((Xm2 @ (1 - Xm2).T + (1 - Xm2) @ Xm2.T).sum()) / max(1, len(mem) * (len(mem) - 1)))
        f = lambda g: [int((cl[G[g]] == c).sum()), int(G[g].sum())]
        row = dict(cluster=int(c), n=int(len(m)), ratio=dbet / dwith, d_between_per_kb=dbet / L, d_nonmember_per_kb=dwith / L, d_within_per_kb=dmm / L, **{g: f(g) for g in ("PanAfrican", "AFR1KG", "SanMbuti", "OutOfAfrica", "EUR", "EAS", "SAS", "Papuan", "Bougainville", "MiddleEast", "AMR1KG", "HGDPOther")})
        # diagnostic sites and tract
        fm = H[:, m].mean(1); fo = H[:, non].mean(1); ds_ = np.where(((fm >= 0.8) & (fo <= 0.1)) | ((fm <= 0.2) & (fo >= 0.9)))[0]; p = pos[ds_]
        runs = []
        if len(p):
            s0 = p[0]; prev = p[0]; cntr = 1
            for x in p[1:]:
                if x - prev > 4000: runs.append((s0, prev, cntr)); s0 = x; cntr = 0
                prev = x; cntr += 1
            runs.append((s0, prev, cntr))
        if runs:
            r = max(runs, key=lambda r: r[2]); row["tract_kb"] = (r[1] - r[0]) / 1e3; row["tract_start"] = int(r[0]); row["tract_end"] = int(r[1]); row["n_diag_sites"] = int(r[2]); row["touches_window_edge"] = bool(r[0] - pos.min() < 3000 or pos.max() - r[1] < 3000)
        out.append(row)
    out.sort(key=lambda r: -r["ratio"])
    return dict(name=name, n_sites=int(S), window_kb=L, cut=cut, clusters=out[:6], n_clusters_ge8=len(out))
R = {}
for f in sorted(os.listdir(SC + "reg")):
    if not f.endswith(".npz"): continue
    nm = f[:-4]
    if nm == "chr10_D": R[nm] = run(nm, 64640000, 64720000)
    else: R[nm] = run(nm)
    t = R[nm]["clusters"][0] if R[nm]["clusters"] else None
    if t: print("%-14s S=%4d top cluster n=%3d ratio %.2f  Pan %s OOA %s Papuan %s tract %s kb%s" % (nm, R[nm]["n_sites"], t["n"], t["ratio"], t["PanAfrican"], t["OutOfAfrica"], t["Papuan"], round(t.get("tract_kb", 0), 1), "*" if t.get("touches_window_edge") else ""))
json.dump(R, open(Y + "results/stageY_scan_clusters.json", "w"), indent=1)
