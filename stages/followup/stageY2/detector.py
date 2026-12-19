# Stage Y2 haplotype-block detector (UNTESTED-HYPOTHESIS WORK): identical recipe to stageY/analyze_Y2.py (Stage T cut = 0.0244 x sites), refactored so it also returns block membership.
import json, numpy as np
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
HS = "/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz"
_hs = np.load(HS, allow_pickle=True); region = _hs["region"]; dataset = _hs["dataset"]; pop = _hs["pop"]
keep = np.isin(dataset, ["1KG", "HGDP"]); hid = np.where(keep)[0]; reg = region[hid]; pp = pop[hid]; ds = dataset[hid]
G = dict(AFR1KG=(ds == "1KG") & (reg == "1KG_AFR"), SanMbuti=(ds == "HGDP") & np.isin(pp, ["San", "Mbuti"]), HGDPAfrica=(ds == "HGDP") & (reg == "AFRICA"),
  EUR=(ds == "1KG") & (reg == "1KG_EUR"), EAS=(ds == "1KG") & (reg == "1KG_EAS"), SAS=(ds == "1KG") & (reg == "1KG_SAS"), AMR1KG=(ds == "1KG") & (reg == "1KG_AMR"),
  Papuan=(ds == "HGDP") & np.isin(pp, ["PapuanSepik", "PapuanHighlands"]), Bougainville=(ds == "HGDP") & (pp == "Bougainville"), MiddleEast=(ds == "HGDP") & (reg == "MIDDLE_EAST"), HGDPOther=(ds == "HGDP") & np.isin(reg, ["EUROPE", "EAST_ASIA", "CENTRAL_SOUTH_ASIA", "AMERICA"]))
G["PanAfrican"] = G["AFR1KG"] | G["SanMbuti"]; G["OutOfAfrica"] = G["EUR"] | G["EAS"] | G["SAS"] | G["Papuan"] | G["Bougainville"]
AFRICANS = G["AFR1KG"] | G["HGDPAfrica"]
def kind(cl):
    pan = cl["PanAfrican"][0] / cl["PanAfrican"][1]; ooa = cl["OutOfAfrica"][0] / cl["OutOfAfrica"][1]
    if pan >= 0.01 and ooa <= 0.002: return "African-only"
    if pan <= 0.002 and ooa >= 0.005: return "non-African"
    return "shared"
def detect(Hall, pos, lo=None, hi=None):
    """Hall: sites x all haplotypes (uint8); returns dict(S, L, clusters(list with 'members' = indices into hid-space), site_index (indices of kept sites in the input arrays), H (sites x hid-haps))."""
    sel = np.ones(len(pos), bool)
    if lo is not None: sel = (pos >= lo) & (pos <= hi)
    si = np.where(sel)[0]; H = Hall[si][:, hid].astype(np.uint8); cnt = H.sum(1); v = (cnt > 0) & (cnt < H.shape[1]); si = si[v]; H = H[v]; P = pos[si]; S = H.shape[0]
    if S < 50: return dict(S=int(S), L=0.0, clusters=[], site_index=si, H=H, pos=P)
    L = (P.max() - P.min()) / 1e3
    keys = [r.tobytes() for r in np.packbits(H.T, axis=1)]; uniq = {}; ui = []
    for i, k in enumerate(keys):
        if k not in uniq: uniq[k] = len(uniq); ui.append(i)
    inv = np.array([uniq[k] for k in keys]); U = H[:, ui].T.astype(np.float32)
    D = U @ (1 - U).T + (1 - U) @ U.T; np.fill_diagonal(D, 0)
    Zl = linkage(squareform(D.astype(np.float64), checks=False), "average"); cut = 0.0244 * S; cl = fcluster(Zl, cut, "distance")[inv]; del D
    rng = np.random.default_rng(1); out = []
    for c in np.unique(cl):
        m = np.where(cl == c)[0]
        if len(m) < 8: continue
        non = np.where(cl != c)[0]; sam = rng.choice(non, min(400, len(non)), replace=False); mem = rng.choice(m, min(100, len(m)), replace=False)
        Xm = H[:, mem].T.astype(np.float32); Xs = H[:, sam].T.astype(np.float32)
        dbet = float((Xm @ (1 - Xs).T + (1 - Xm) @ Xs.T).mean()); dnn = (Xs @ (1 - Xs).T + (1 - Xs) @ Xs.T); dwith = float(dnn.sum() / (len(sam) * (len(sam) - 1)))
        f = lambda g: [int((cl[G[g]] == c).sum()), int(G[g].sum())]
        row = dict(cluster=int(c), n=int(len(m)), ratio=dbet / dwith, d_between_per_kb=dbet / L, d_nonmember_per_kb=dwith / L, members=m, **{g: f(g) for g in ("PanAfrican", "AFR1KG", "SanMbuti", "OutOfAfrica", "EUR", "EAS", "SAS", "Papuan", "Bougainville", "MiddleEast", "AMR1KG", "HGDPOther")})
        fm = H[:, m].mean(1); fo = H[:, non].mean(1); dsites = np.where(((fm >= 0.8) & (fo <= 0.1)) | ((fm <= 0.2) & (fo >= 0.9)))[0]; p = P[dsites]; runs = []
        if len(p):
            s0 = prev = p[0]; c0 = 1; ids = [dsites[0]]; cur = [dsites[0]]
            for x, ix in zip(p[1:], dsites[1:]):
                if x - prev > 4000: runs.append((s0, prev, c0, cur)); s0 = x; c0 = 0; cur = []
                prev = x; c0 += 1; cur.append(ix)
            runs.append((s0, prev, c0, cur))
        if runs:
            r = max(runs, key=lambda r: r[2]); row.update(tract_kb=(r[1] - r[0]) / 1e3, tract_start=int(r[0]), tract_end=int(r[1]), n_diag_sites=int(r[2]), diag_idx=np.array(r[3]), touches_window_edge=bool(r[0] - P.min() < 3000 or P.max() - r[1] < 3000))
        row["kind"] = kind(row); out.append(row)
    out.sort(key=lambda r: -r["ratio"])
    return dict(S=int(S), L=float(L), cut=float(cut), clusters=out, n_clusters_ge8=len(out), site_index=si, H=H, pos=P)
def qualifying(res):
    return [c for c in res["clusters"] if c["ratio"] >= 2.0 and c["n"] <= 700]
