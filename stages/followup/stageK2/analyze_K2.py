# Stage K(a)+(c) (UNTESTED-HYPOTHESIS WORK).
# (a) D&S-2020-style high-frequency gap, TRACE shared_all6 units vs K=10 matched controls (stage H design, hlib.py), AFR frequencies (1KG phase 3, 1322 haplotypes,
#     projected to 100), conditioned on Denisova-derived alleles ("filtered", weight 1 hom / 0.5 het) vs all derived alleles ("unfiltered"); Vindija-filtered recomputed
#     the same way for a like-for-like comparison. Controls come only from the random-pool pieces that were streamed (byte cap).
# (c) Denisova-derived-allele rate at Africa-only derived variants inside vs outside stage J hmmix calls (chr15/16/20/21 pieces only).
import sys, os, glob, json, random, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageH"); import hlib as H
K = "/workspace/ghost-dna/followup/stageK2/"; SC = K + "scratch/"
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
C_donly = sfs(seg & (den >= 1) & (vin == 0), den / 2.0); C_both = sfs(seg & (den >= 1) & (vin >= 1), den / 2.0); C_vonly = sfs(seg & (den == 0) & (vin >= 1), vin / 2.0)
ddv = np.bincount(sb[pol & (den >= 1)], minlength=nb).astype(float)
streamed = np.array([int(p) in got for p in H.piece])
H.Ppcs = [v for v in H.Ppcs if int(H.piece[v[0]]) in got]
KSUB = int(os.environ.get("KSUB", 0))
_B = np.load("/workspace/ghost-dna/followup/stageE/results/stageE_bins_hg19.npz"); _P = sorted({int(p) for p, k in zip(_B["piece"], _B["cls"]) if str(k) == "P"}, key=int)
_Pp = [p for p in {int(p) for p, k in zip(_B["piece"], _B["cls"]) if str(k) == "P"}]
_pp = sorted(_Pp)   # same construction order as fetch_K: dict insertion order of pieces in the bins file
_ins = []; _seen = set()
for p, k in zip(_B["piece"], _B["cls"]):
    if int(p) not in _seen: _seen.add(int(p)); _ins.append((int(p), str(k)))
_Pord = [p for p, k in _ins if k == "P"]; random.Random(20261217).shuffle(_Pord); _rank = {p: i for i, p in enumerate(_Pord)}
if KSUB: H.Ppcs = [v for v in H.Ppcs if _rank[int(H.piece[v[0]])] < KSUB]
def cov_den(ii):
    l = len(ii) * 1000.0; c = dc[ii].sum(); return np.array([c / l, np.log(H.ns[ii].sum() / l * 1e3 + 1), (H.yp[ii].sum() + 1) / (c + 1) * 1e3, (ddv[ii].sum() + 1) / (c + 1) * 1e3])
sub = [s for s in H.make_sub() if streamed[s["ii"]].all()]; nu = len(H.U)
out = dict(pieces_streamed=len(got), P_pieces_used=len(H.Ppcs), P_Mb=sum(len(v) for v in H.Ppcs) / 1e3, sub_units=len(sub), S_units=len(set(s["u"] for s in sub)),
           denisova_called_frac_of_1kg_sites=float((den[pol] >= 0).mean()), gaps={})
for cname, covf in (("vindija_cov", H.base_cov), ("denisova_cov", cov_den)):
    ctrl = H.match(sub, covf); used = sorted(set(s["u"] for s in sub))
    for nm, C in (("unfiltered_all_derived", C_unf), ("denisova_filtered", C_den), ("vindija_filtered_AFR", C_vin), ("denisova_only_not_vindija", C_donly), ("denisova_and_vindija", C_both), ("vindija_only_not_denisova", C_vonly)):
        US, UC = H.unit_tables(sub, ctrl, C, nu); g, ci, _ = H.gap_boot(US, UC, idx=used)
        out["gaps"]["%s|%s" % (nm, cname)] = dict(gap=round(g, 3), ci=[round(x, 3) for x in ci], S_excess=round(H.exc(US[used].sum(0), *H.masks(100)), 3), ctrl_excess=round(H.exc(UC[used].sum(0), *H.masks(100)), 3), n_sites_S=float(US[used][:, 1:100].sum()))
    if cname == "denisova_cov":   # enrichment of Denisova-derived per called site, S vs controls
        ii_s = np.concatenate([s["ii"] for s in sub]); ii_c = np.concatenate(ctrl)
        out["denisova_derived_per_called_S_over_ctrl"] = float((ddv[ii_s].sum() / dc[ii_s].sum()) / (ddv[ii_c].sum() / dc[ii_c].sum()))

nm_out = "stageK2_gap_full%s.json" % ("_K%d" % KSUB if KSUB else "")
out["control_pieces_total"] = len(_Pord); out["control_pieces_streamed"] = int(sum(1 for p in _Pord if p in got)); out["ksub"] = KSUB
json.dump(out, open(K + "results/" + nm_out, "w"), indent=1)
print(nm_out, json.dumps({k: v for k, v in out.items() if k != "gaps"}))
for k_, v in out["gaps"].items(): print("%-52s gap %+.3f [%+.3f, %+.3f]  S %.3f ctrl %.3f" % (k_, v["gap"], *v["ci"], v["S_excess"], v["ctrl_excess"]))
