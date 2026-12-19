# Stage Q (UNTESTED-HYPOTHESIS WORK): do a few windows drive the Neanderthal-minus-Denisovan excess in Africa-private windows? No downloads: uses only saved per-window data.
# Saved per-window archaic counts that still exist: Vindija N_out/N_in/N_H for the 150 Yoruba Africa-private windows (stage I, stageI_real_windows.json; same rows stage N used,
# reproducing stage N's Vindija A +0.60 and N_out/N_H 3.49). Denisova and Altai per-window counts were in stage N scratch, which was deleted, so the PAIRED Vin-Den difference cannot be recomputed per window.
# San+Mbuti: stage L Vindija rows (earlier pipeline) cover only part of the 87 private windows; used as a supplementary check.
import json, numpy as np
F = "/workspace/ghost-dna/followup/"; Q = F + "stageQ/"
I = json.load(open(F + "stageI/results/stageI_real_windows.json")); pg = I["pi_genome"]; ws = I["windows"]
dep = np.array([w["dxy"] / pg for w in ws]); q50 = np.percentile(dep[[w["cls"] == "X" for w in ws]], 50)
Y = [w for w, x in zip(ws, dep) if x >= q50 and w["cls"] == "X" and w["minor_nonafr"] == w["minor_nonafr"] and w["minor_nonafr"] < 0.01]
DEN_A, DEN_SE = 0.34, 0.107     # stage N Yoruba Denisova A +0.34 [+0.13, +0.55] (aggregate; per-window not saved)
MHC = ("6", 28477797, 33448354)  # hg19 MHC (GRCh37 alt-locus region)
def agg(rows):
    o = sum(w["N_out"] for w in rows); i = sum(w["N_in"] for w in rows); h = sum(w["N_H"] for w in rows); return ((o - i) / (o + i) if o + i else np.nan), (o / h if h else np.nan)
def jk(rows):
    b = {}
    for w in rows: b.setdefault((w["ch"], w["s0"] // 1000000), []).append(w)
    keys = list(b); n = len(keys); A0 = agg(rows)[0]
    vals = np.array([agg([w for k in keys if k != kk for w in b[k]])[0] for kk in keys]); se = np.sqrt((n - 1) / n * ((vals - vals.mean()) ** 2).sum()); return A0, se, n
def analyse(rows, label):
    out = {"label": label, "n": len(rows)}; A0, R0 = agg(rows); a, se, nb = jk(rows); out["A"] = dict(v=A0, se=se, lo=A0 - 1.96 * se, hi=A0 + 1.96 * se, blocks=nb); out["R"] = R0
    out["implied_excess_vs_den"] = dict(v=A0 - DEN_A, se=float(np.hypot(se, DEN_SE)))
    o = np.array([w["N_out"] for w in rows], float); i_ = np.array([w["N_in"] for w in rows], float); n = o + i_
    contrib = (o - i_) - A0 * n                     # linearised contribution to A's numerator (sums to 0)
    loo = np.array([A0 - agg(rows[:k] + rows[k + 1:])[0] for k in range(len(rows))])
    out["loo"] = dict(max=float(loo.max()), min=float(loo.min()), range_A=[float(A0 - loo.max()), float(A0 - loo.min())])
    order = np.argsort(-contrib); drops = {}
    for k in (1, 3, 5, 10, 15, 20):
        if k > len(rows) // 3: continue
        keep = [rows[j] for j in range(len(rows)) if j not in set(order[:k])]; a, s, _ = jk(keep); drops[k] = dict(A=a, se=s, excess=a - DEN_A, excess_se=float(np.hypot(s, DEN_SE)))
    out["drop_top"] = drops
    # greedy: how many top contributors must go before Vindija A falls to Denisova's +0.34 (and before the implied excess's 95% CI includes 0)
    kk = None; kc = None
    for k in range(1, len(rows) - 5):
        keep = [rows[j] for j in range(len(rows)) if j not in set(order[:k])]; a = agg(keep)[0]
        if kc is None:
            _, s, _ = jk(keep)
            if a - DEN_A - 1.96 * np.hypot(s, DEN_SE) <= 0: kc = k
        if a <= DEN_A: kk = k; break
    out["breakdown_k_to_den"] = kk; out["breakdown_k_ci_includes0"] = kc
    tot = np.abs(n).sum(); s_n = np.sort(n)[::-1]; out["site_share_top"] = {k: float(s_n[:k].sum() / tot) for k in (1, 5, 10)}
    pos = contrib[contrib > 0]; out["positive_contrib_share_top"] = {k: float(np.sort(pos)[::-1][:k].sum() / pos.sum()) for k in (1, 5, 10)}
    # heterogeneity: are windows more variable than a homogeneous binomial with p = (1+A)/2? (chi-square over windows with n>0; parametric bootstrap for max contribution)
    p = (1 + A0) / 2; m = n > 0; chi = float((((o[m] - n[m] * p) ** 2) / (n[m] * p * (1 - p))).sum()); df = int(m.sum() - 1)
    rng = np.random.default_rng(20261217); mx = []; chis = []
    for _ in range(2000):
        ob = rng.binomial(n.astype(int), p); c = (2 * ob - n) - A0 * n; mx.append(c.max()); chis.append((((ob[m] - n[m] * p) ** 2) / (n[m] * p * (1 - p))).sum())
    out["heterogeneity"] = dict(chi2=chi, df=df, p_boot=float(np.mean(np.array(chis) >= chi)), max_contrib=float(contrib.max()), p_max_contrib=float(np.mean(np.array(mx) >= contrib.max())))
    # per chromosome
    pc = {}
    for c in sorted({w["ch"] for w in rows}, key=lambda x: (len(x), x)):
        rr = [w for w in rows if w["ch"] == c]; rest = [w for w in rows if w["ch"] != c]; pc[c] = dict(n=len(rr), sites=int(sum(w["N_out"] + w["N_in"] for w in rr)), A=agg(rr)[0], A_without=agg(rest)[0])
    out["per_chrom"] = pc; lw = [v["A_without"] for v in pc.values()]; out["leave_chrom_out_range"] = [float(min(lw)), float(max(lw))]
    # flagged windows: top 10 contributors with location and problem-region flags
    top = []
    for j in order[:10]:
        w = rows[j]; top.append(dict(ch=w["ch"], s0=int(w["s0"]), N_out=int(w["N_out"]), N_in=int(w["N_in"]), N_H=int(w["N_H"]), contrib=float(contrib[j]), loo=float(loo[j]), segdup=bool(w.get("segdup", False)), hwe_n=int(w.get("hwe_n", 0)),
                        mhc=bool(w["ch"] == MHC[0] and MHC[1] <= w["s0"] <= MHC[2]), dxy=w["dxy"], nmin=w["nmin"], minor_nonafr=w["minor_nonafr"]))
    out["top10"] = top
    flags = dict(segdup=sum(bool(w.get("segdup")) for w in rows), hwe2=sum(w.get("hwe_n", 0) >= 2 for w in rows), mhc=sum(w["ch"] == MHC[0] and MHC[1] <= w["s0"] <= MHC[2] for w in rows))
    clean = [w for w in rows if not w.get("segdup") and w.get("hwe_n", 0) < 2 and not (w["ch"] == MHC[0] and MHC[1] <= w["s0"] <= MHC[2])]
    a, s, _ = jk(clean); out["flags"] = flags; out["clean"] = dict(n=len(clean), A=a, se=s, excess=a - DEN_A)
    # same 1-Mb block clustering: windows sharing a block
    blk = {}
    for w in rows: blk.setdefault((w["ch"], w["s0"] // 1000000), 0); blk[(w["ch"], w["s0"] // 1000000)] += 1
    out["max_windows_per_1Mb_block"] = max(blk.values())
    out["_arrays"] = dict(contrib=contrib.tolist(), loo=loo.tolist(), n=n.tolist(), ch=[w["ch"] for w in rows], s0=[int(w["s0"]) for w in rows])
    return out
res = {"yoruba_vindija": analyse(Y, "Yoruba Africa-private, Vindija 33.19 (150 windows, stage I/N rows)")}
# San+Mbuti supplementary: stage L Vindija rows matching the 87 stage L2/N private windows
W = json.load(open(F + "stageL2/results/stageL2_windows_selected.json")); sp = [w for w in W["selected"] if w["set"] == "private"]
L = json.load(open(F + "stageL/results/stageL_windows.json")); Lr = {}
for k in ("L2_rows",):
    for w in L[k]: Lr.setdefault((w["ch"], w["s0"]), w)
S = [Lr[(w["ch"], w["s0"])] for w in sp if (w["ch"], w["s0"]) in Lr and Lr[(w["ch"], w["s0"])]["N_out"] + Lr[(w["ch"], w["s0"])]["N_in"] >= 0]
DEN_A0, DEN_SE0 = DEN_A, DEN_SE; DEN_A, DEN_SE = 0.30, 0.133      # San+Mbuti Denisova A +0.30 [+0.04, +0.56] (stage L2)
res["san_vindija_partial"] = analyse(S, "San+Mbuti Africa-private, Vindija (stage L rows; %d of 87 windows)" % len(S)); DEN_A, DEN_SE = DEN_A0, DEN_SE0
json.dump(res, open(Q + "results/stageQ_robustness.json", "w"), indent=1, default=float)
for k, o in res.items():
    print("==", o["label"]); print(" A %+.3f [%+.2f,%+.2f] (blocks %d) R %.2f | implied excess vs Den %+.2f (se %.2f)" % (o["A"]["v"], o["A"]["lo"], o["A"]["hi"], o["A"]["blocks"], o["R"], o["implied_excess_vs_den"]["v"], o["implied_excess_vs_den"]["se"]))
    print(" LOO A range %+.3f..%+.3f" % tuple(o["loo"]["range_A"]), "| leave-chrom-out %+.3f..%+.3f" % tuple(o["leave_chrom_out_range"]))
    for kk, d in o["drop_top"].items(): print("  drop top %2d: A %+.3f (se %.3f) excess %+.2f (se %.2f)" % (kk, d["A"], d["se"], d["excess"], d["excess_se"]))
    print(" breakdown k (A<=Den):", o["breakdown_k_to_den"], "| k until excess CI includes 0:", o["breakdown_k_ci_includes0"], "| site share top1/5/10", {k: round(v, 3) for k, v in o["site_share_top"].items()}, "| pos-contrib share", {k: round(v, 3) for k, v in o["positive_contrib_share_top"].items()})
    print(" heterogeneity", {k: round(v, 3) if isinstance(v, float) else v for k, v in o["heterogeneity"].items()}, "| flags", o["flags"], "clean", {k: round(v, 3) if isinstance(v, float) else v for k, v in o["clean"].items()}, "| max win/1Mb", o["max_windows_per_1Mb_block"])
    print(" per chrom:", " ".join("%s:n%d A%+.2f w/o%+.2f" % (c, v["n"], v["A"], v["A_without"]) for c, v in o["per_chrom"].items()))
    for t in o["top10"][:10]: print("   top chr%s:%d out%d in%d H%d contrib%+.1f loo%+.3f segdup%s hwe%d mhc%s dxy%.4f nmin%d" % (t["ch"], t["s0"], t["N_out"], t["N_in"], t["N_H"], t["contrib"], t["loo"], t["segdup"], t["hwe_n"], t["mhc"], t["dxy"], t["nmin"]))
