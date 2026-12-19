# Stage Q2 (UNTESTED-HYPOTHESIS WORK): PAIRED per-window robustness of the Vindija-minus-Denisova excess in Africa-private windows (Yoruba 150, San+Mbuti 87).
# Step 1 (needs q2/scratch): build compact per-window count tables -> stageQ/results/stageQ2_perwindow_{yri,san}.json (kept permanently).
# Step 2 (needs only those tables): leave-one-out, drop top 1/3/5/10, breakdown point, per chromosome, flagged-region drops; 1-Mb block jackknife (as stage N).
import json, os, sys, numpy as np
F = "/workspace/ghost-dna/followup/"; Q = F + "stageQ/"; RES = Q + "results/"
MHC = ("6", 28477797, 33448354)
def build():
    sys.path.insert(0, Q + "q2"); import lib_Q2 as B
    J = json.load(open(B.SC + "jobs.json")); I = json.load(open(F + "stageI/results/stageI_real_windows.json"))["windows"]
    vin_stored = {(w["ch"], w["s0"]): w for w in I}
    # 50-kb stage I scan rows carry the segdup / HWE flags; map a 10-kb window to the stage I row whose 50-kb 'win' contains it (when one exists)
    flag50 = {}
    for w in I:
        if "win" in w: flag50[(w["ch"], w["win"][0])] = (bool(w.get("segdup")), int(w.get("hwe_n", 0)))
    def flags(ch, s0):
        f = flag50.get((ch, s0 // 50000 * 50000)); mhc = ch == MHC[0] and MHC[1] <= s0 <= MHC[2]
        return dict(segdup=None if f is None else f[0], hwe_n=None if f is None else f[1], mhc=bool(mhc))
    out = {}
    for tgt in ("san", "yri"):
        rows = []
        for x in J[tgt]:
            if tgt == "san" and x["set"] != "private": continue
            d = B.load_san(x) if tgt == "san" else B.load_yri(x, vin_stored)
            if d is None: rows.append(dict(ch=x["ch"], s0=int(x["s0"]), missing=True)); continue
            cv = B.counts(d, "vin"); cd = B.counts(d, "den")
            rows.append(dict(ch=d["ch"], s0=int(d["s0"]), dxy=float(x["dxy"]), nmin=int(x["nmin"]), ndiag=int(x["ndiag"]), split_match=bool(d["match"]), n_diag_sites=int(len(d["kind"])),
                             vin=None if cv is None else [int(v) for v in cv], den=None if cd is None else [int(v) for v in cd], **flags(d["ch"], int(d["s0"]))))
        out[tgt] = rows
        json.dump(dict(target=tgt, note="UNTESTED HYPOTHESIS work. Per-window counts [N_out, N_in, N_H] for Vindija 33.19 and Altai Denisovan (snpAD, Pruefer 2017) at the stage I/L2 clade-split diagnostic sites; CpG dropped; missing calls excluded. Yoruba Vindija counts are the stored stage I counts (as in stages K and N). Flags: segdup/hwe_n from the stage I 50-kb scan row containing the window (null = no such row), MHC by hg19 coordinates.", windows=rows),
                  open(RES + "stageQ2_perwindow_%s.json" % tgt, "w"), indent=0)
    return out
def AA(rows, tg):
    o = sum(r[tg][0] for r in rows); i = sum(r[tg][1] for r in rows); return (o - i) / (o + i) if o + i else np.nan
def dA(rows): return AA(rows, "vin") - AA(rows, "den")
def jk(rows, f=dA):
    b = {}
    for r in rows: b.setdefault((r["ch"], r["s0"] // 1000000), []).append(r)
    ks = list(b); n = len(ks); v0 = f(rows)
    vals = np.array([f([r for k in ks if k != kk for r in b[k]]) for kk in ks]); return v0, float(np.sqrt((n - 1) / n * ((vals - vals.mean()) ** 2).sum())), n
def analyse(rows, label):
    o = dict(label=label, n=len(rows)); v, s, nb = jk(rows); o["dA"] = dict(v=v, se=s, lo=v - 1.96 * s, hi=v + 1.96 * s, blocks=nb)
    for tg in ("vin", "den"): a, sa, _ = jk(rows, lambda rr: AA(rr, tg)); o["A_" + tg] = dict(v=a, se=sa)
    tot = {tg: sum(r[tg][0] + r[tg][1] for r in rows) for tg in ("vin", "den")}; Av, Ad = o["A_vin"]["v"], o["A_den"]["v"]
    contrib = np.array([((r["vin"][0] - r["vin"][1]) - Av * (r["vin"][0] + r["vin"][1])) / tot["vin"] - ((r["den"][0] - r["den"][1]) - Ad * (r["den"][0] + r["den"][1])) / tot["den"] for r in rows])
    loo = np.array([v - dA(rows[:k] + rows[k + 1:]) for k in range(len(rows))]); o["loo"] = dict(max=float(loo.max()), min=float(loo.min()), range=[float(v - loo.max()), float(v - loo.min())])
    order = np.argsort(-contrib); o["drop_top"] = {}
    for k in (1, 3, 5, 10, 15, 20):
        keep = [rows[j] for j in range(len(rows)) if j not in set(order[:k].tolist())]; a, sa, _ = jk(keep); o["drop_top"][k] = dict(v=a, se=sa, lo=a - 1.96 * sa, hi=a + 1.96 * sa)
    kz = kc = None
    for k in range(1, len(rows) - 10):
        keep = [rows[j] for j in range(len(rows)) if j not in set(order[:k].tolist())]
        if kc is None:
            a, sa, _ = jk(keep)
            if a - 1.96 * sa <= 0: kc = k
        if dA(keep) <= 0: kz = k; break
    o["breakdown_k_dA_le_0"] = kz; o["breakdown_k_ci_includes_0"] = kc
    pos = contrib[contrib > 0]; o["pos_contrib_share_top"] = {k: float(np.sort(pos)[::-1][:k].sum() / pos.sum()) for k in (1, 5, 10)}
    pc = {}
    for c in sorted({r["ch"] for r in rows}, key=lambda x: (len(x), x)):
        rr = [r for r in rows if r["ch"] == c]; rest = [r for r in rows if r["ch"] != c]; pc[c] = dict(n=len(rr), dA=dA(rr), dA_without=dA(rest))
    o["per_chrom"] = pc; lw = [x["dA_without"] for x in pc.values()]; o["leave_chrom_out_range"] = [float(min(lw)), float(max(lw))]
    fl = dict(segdup=sum(r["segdup"] is True for r in rows), hwe2=sum((r["hwe_n"] or 0) >= 2 for r in rows), mhc=sum(r["mhc"] for r in rows), flag_unknown=sum(r["segdup"] is None for r in rows))
    clean = [r for r in rows if not r["segdup"] and (r["hwe_n"] or 0) < 2 and not r["mhc"]]; a, sa, _ = jk(clean); o["flags"] = fl; o["clean"] = dict(n=len(clean), v=a, se=sa)
    sm = [r for r in rows if r["split_match"]]; a, sa, _ = jk(sm); o["split_match_only"] = dict(n=len(sm), v=a, se=sa)
    o["top10"] = [dict(ch=rows[j]["ch"], s0=rows[j]["s0"], vin=rows[j]["vin"], den=rows[j]["den"], contrib=float(contrib[j]), loo=float(loo[j]), segdup=rows[j]["segdup"], hwe_n=rows[j]["hwe_n"], mhc=rows[j]["mhc"], dxy=rows[j]["dxy"]) for j in order[:10]]
    o["_arrays"] = dict(contrib=contrib.tolist(), loo=loo.tolist(), ch=[r["ch"] for r in rows], s0=[r["s0"] for r in rows])
    return o
if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "build": build()
    res = {}
    for tgt, lab in (("yri", "Yoruba Africa-private (1000 Genomes)"), ("san", "San+Mbuti Africa-private (gnomAD HGDP+1KG)")):
        W = json.load(open(RES + "stageQ2_perwindow_%s.json" % tgt))["windows"]; rows = [r for r in W if not r.get("missing") and r["vin"] is not None and r["den"] is not None]
        print(tgt, "windows", len(W), "usable", len(rows), "missing", sum(1 for r in W if r.get("missing")))
        res[tgt] = analyse(rows, lab)
    json.dump(res, open(RES + "stageQ2_paired.json", "w"), indent=1, default=float)
    for k, o in res.items():
        print("==", o["label"], "n", o["n"]); print(" dA %+.3f [%+.2f,%+.2f] (blocks %d) | A vin %+.2f den %+.2f" % (o["dA"]["v"], o["dA"]["lo"], o["dA"]["hi"], o["dA"]["blocks"], o["A_vin"]["v"], o["A_den"]["v"]))
        print(" LOO range %+.3f..%+.3f | leave-chrom-out %+.3f..%+.3f" % (*o["loo"]["range"], *o["leave_chrom_out_range"]))
        for kk, d in o["drop_top"].items(): print("  drop top %2s: dA %+.3f [%+.2f,%+.2f]" % (kk, d["v"], d["lo"], d["hi"]))
        print(" breakdown k dA<=0:", o["breakdown_k_dA_le_0"], "| k CI incl 0:", o["breakdown_k_ci_includes_0"], "| pos share", {a: round(b, 3) for a, b in o["pos_contrib_share_top"].items()})
        print(" flags", o["flags"], "clean n%d %+.3f (%.3f)" % (o["clean"]["n"], o["clean"]["v"], o["clean"]["se"]), "| split-match only n%d %+.3f (%.3f)" % (o["split_match_only"]["n"], o["split_match_only"]["v"], o["split_match_only"]["se"]))
        print(" per chrom:", " ".join("%s:n%d %+.2f w/o%+.2f" % (c, v["n"], v["dA"], v["dA_without"]) for c, v in o["per_chrom"].items()))
        for t in o["top10"]: print("   chr%s:%d vin%s den%s contrib%+.4f loo%+.3f segdup%s hwe%s mhc%s" % (t["ch"], t["s0"], t["vin"], t["den"], t["contrib"], t["loo"], t["segdup"], t["hwe_n"], t["mhc"]))
