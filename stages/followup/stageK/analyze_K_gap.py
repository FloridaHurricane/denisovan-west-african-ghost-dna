# Stage K(a)+(c) (UNTESTED-HYPOTHESIS WORK).
# (a) D&S-2020-style high-frequency gap, TRACE shared_all6 units vs K=10 matched controls (stage H design, hlib.py), AFR frequencies (1KG phase 3, 1322 haplotypes,
#     projected to 100), conditioned on Denisova-derived alleles ("filtered", weight 1 hom / 0.5 het) vs all derived alleles ("unfiltered"); Vindija-filtered recomputed
#     the same way for a like-for-like comparison. Controls come only from the random-pool pieces that were streamed (byte cap).
# (c) Denisova-derived-allele rate at Africa-only derived variants inside vs outside stage J hmmix calls (chr15/16/20/21 pieces only).
import sys, os, glob, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); import hlib as H
K = "/workspace/ghost-dna/followup/stageK/"; SC = K + "scratch/"
S1 = np.load("/workspace/ghost-dna/followup/stageH/results/stageH_1kg_sites.npz"); VD = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_vindija_derived_sites_hg19.npz")
got = {int(os.path.basename(f)[:-4]): f for f in glob.glob(SC + "piece/*.npz")}
nb = H.nbin; dc = np.zeros(nb); key = {(int(p), int(s)): i for i, (p, s) in enumerate(zip(H.piece, H.bst))}
den = np.full(len(S1["pos"]), -1, np.int8); idx_piece = {}
order = np.argsort(S1["piece"], kind="stable"); sp = S1["piece"][order]
for pc, f in got.items():
    z = np.load(f); lo, hi = np.searchsorted(sp, pc), np.searchsorted(sp, pc, "right"); ii = order[lo:hi]
    assert len(ii) == len(z["pos"]) and (S1["pos"][ii] == z["pos"]).all()
    aa = S1["aa"][ii]; ref = S1["ref"][ii]; alt = S1["alt"][ii]; dera = np.where(aa == ref, alt, ref); g = z["dg"]; ok = g[:, 0] >= 0
    den[ii] = np.where(ok, (g[:, 0] == dera).astype(int) + (g[:, 1] == dera).astype(int), -1)
    for k_, c in enumerate(z["called"]):
        j = key.get((pc, int(z["b0"]) + 1000 * k_))
        if j is not None: dc[j] = c
sb = H.site_bin(S1["piece"], S1["pos"]); afr = S1["afr"]; ac = S1["ac"]; aa = S1["aa"]; ref = S1["ref"]; alt = S1["alt"]
pol = (sb >= 0) & ((aa == ref) | (aa == alt)); der = np.where(aa == ref, afr, 1322 - afr); seg = pol & (der > 0) & (der < 1322)
Pm = H.Pm(1322, 100)
vkey = set(zip(VD["piece"].tolist(), VD["pos"].tolist())); varch = dict(zip(zip(VD["piece"].tolist(), VD["pos"].tolist()), VD["arch"].tolist()))
vin = np.array([varch.get((int(p), int(q)), 0) for p, q in zip(S1["piece"], S1["pos"])], np.int8)   # Vindija derived count (0 = ancestral OR not called)
def sfs(mask, w):
    C = np.zeros((nb, 101)); np.add.at(C, sb[mask], Pm[der[mask]] * w[mask][:, None]); return C
ones = np.ones(len(der))
C_unf = sfs(seg, ones); C_den = sfs(seg & (den >= 1), den / 2.0); C_vin = sfs(seg & (vin >= 1), vin / 2.0)
C_donly = sfs(seg & (den >= 1) & (vin == 0), den / 2.0); C_both = sfs(seg & (den >= 1) & (vin >= 1), den / 2.0)
ddv = np.bincount(sb[pol & (den >= 1)], minlength=nb).astype(float)
streamed = np.array([int(p) in got for p in H.piece])
H.Ppcs = [v for v in H.Ppcs if int(H.piece[v[0]]) in got]
def cov_den(ii):
    l = len(ii) * 1000.0; c = dc[ii].sum(); return np.array([c / l, np.log(H.ns[ii].sum() / l * 1e3 + 1), (H.yp[ii].sum() + 1) / (c + 1) * 1e3, (ddv[ii].sum() + 1) / (c + 1) * 1e3])
sub = [s for s in H.make_sub() if streamed[s["ii"]].all()]; nu = len(H.U)
out = dict(pieces_streamed=len(got), P_pieces_used=len(H.Ppcs), P_Mb=sum(len(v) for v in H.Ppcs) / 1e3, sub_units=len(sub), S_units=len(set(s["u"] for s in sub)),
           denisova_called_frac_of_1kg_sites=float((den[pol] >= 0).mean()), gaps={})
for cname, covf in (("vindija_cov", H.base_cov), ("denisova_cov", cov_den)):
    ctrl = H.match(sub, covf); used = sorted(set(s["u"] for s in sub))
    for nm, C in (("unfiltered_all_derived", C_unf), ("denisova_filtered", C_den), ("vindija_filtered_AFR", C_vin), ("denisova_only_not_vindija", C_donly), ("denisova_and_vindija", C_both)):
        US, UC = H.unit_tables(sub, ctrl, C, nu); g, ci, _ = H.gap_boot(US, UC, idx=used)
        out["gaps"]["%s|%s" % (nm, cname)] = dict(gap=round(g, 3), ci=[round(x, 3) for x in ci], S_excess=round(H.exc(US[used].sum(0), *H.masks(100)), 3), ctrl_excess=round(H.exc(UC[used].sum(0), *H.masks(100)), 3), n_sites_S=float(US[used][:, 1:100].sum()))
    if cname == "denisova_cov":   # enrichment of Denisova-derived per called site, S vs controls
        ii_s = np.concatenate([s["ii"] for s in sub]); ii_c = np.concatenate(ctrl)
        out["denisova_derived_per_called_S_over_ctrl"] = float((ddv[ii_s].sum() / dc[ii_s].sum()) / (ddv[ii_c].sum() / dc[ii_c].sum()))
# (c) hmmix calls
cov = {t: {} for t in ("NA", "NA_LWK")}
for t in cov:
    J = json.load(open("/workspace/ghost-dna/followup/stageJ/results/stageJ_real_segments_%s.json" % t))
    for hap, c, s, e, p in J["segments"]: cov[t].setdefault(c[3:], []).append((s, e))
mid = H.bst + 500; chs = H.ch
hc = {t: np.zeros(nb, int) for t in cov}
for t in cov:
    for c, L in cov[t].items():
        m = np.where(chs == c)[0]
        if len(m) == 0: continue
        s = np.array([x[0] for x in L]); e = np.array([x[1] for x in L])
        for j in m: hc[t][j] = int(((s <= mid[j]) & (e > mid[j])).sum())
inJ = np.isin(chs, ["15", "16", "20", "21"]) & streamed
nonafr_der = np.where(aa == ref, ac - afr, 3686 - (ac - afr))
afronly = seg & (nonafr_der <= 0) & (den >= 0) & inJ[np.maximum(sb, 0)]
allder = seg & (den >= 0) & inJ[np.maximum(sb, 0)]
out["hmmix_denisova"] = {}
for t in cov:
    h = hc[t][np.maximum(sb, 0)]; res = {}
    for lab, lo, hi in (("0_haps", 0, 0), ("1-2_haps", 1, 2), ("3-5_haps", 3, 5), (">=6_haps", 6, 99), ("any_call", 1, 99)):
        mm = (h >= lo) & (h <= hi)
        a = afronly & mm; b = allder & mm
        res[lab] = dict(n_africa_only=int(a.sum()), den_derived_share_africa_only=float((den[a] >= 1).mean()) if a.any() else None,
                        n_all=int(b.sum()), den_derived_share_all=float((den[b] >= 1).mean()) if b.any() else None,
                        vin_derived_share_africa_only_lowerbound=float((vin[a] >= 1).mean()) if a.any() else None)
    out["hmmix_denisova"][t] = res
json.dump(out, open(K + "results/stageK_gap_hmmix_denisova.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "hmmix_denisova"}, indent=0)[:3000]); print(json.dumps(out["hmmix_denisova"])[:2500])
