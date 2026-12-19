# Stage Y2 part 1: compare each qualifying block (ratio>=2, n 8-700) with Altai Denisovan and Vindija 33.19, vs ordinary human haplotypes. Untested hypothesis.
import sys, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt
Y2 = "/workspace/ghost-dna/followup/stageY2/"; SL = Y2 + "scratch/reg/"
names0 = ['chr1_153520','chr2_139957','chr2_213525','chr5_35539','chr5_105089','chr9_117892','chr9_118072','chr10_64745','chr10_120660','chr11_127670','chr15_59732','chr15_60147','chr17_39008','chr20_6371','chr21_24805']
names = [k for k, v in json.load(open(Y2 + "results/baseline_detect.json"))["baseline"].items() if v["n_afr_only"] > 0]
loci = {l["name"]: l for l in json.load(open("/workspace/ghost-dna/followup/stageY/results/loci.json"))}
rng = np.random.default_rng(3)
def mism(X, g, span):  # X: sites x haps (0/1), g: archaic alt-count (-1 missing); returns mean mismatch fraction per hap-averaged, called sites
    ok = span & (g >= 0)
    if ok.sum() < 20: return None, int(ok.sum())
    return float(np.abs(X[ok].astype(np.float32) - (g[ok] / 2.0)[:, None]).mean()), int(ok.sum())
def block_metrics(H, P, den, vin, mem, span, diag_idx, ordA, ordO, kb):
    out = {}
    for lab, g in (("den", den), ("vin", vin)):
        b, n = mism(H[:, mem], g, span); a, _ = mism(H[:, ordA], g, span); o, _ = mism(H[:, ordO], g, span)
        out[lab] = dict(block=b, ordinary_african=a, ordinary_nonafrican=o, called_sites=n, called_per_kb=n / kb)
    # allele sharing at block-diagnostic sites: block allele = majority allele in block
    fm = H[:, mem].mean(1); bal = (fm >= 0.5).astype(int); sh = {}
    for lab, g in (("den", den), ("vin", vin)):
        ids = np.array([i for i in diag_idx if g[i] >= 0]); 
        if len(ids) == 0: sh[lab] = [None, 0]; continue
        match = np.mean([(g[i] / 2.0 == bal[i]) for i in ids]); sh[lab] = [float(match), int(len(ids))]
    out["diag_allele_shared"] = sh
    return out
def classify(m):
    d, v = m["den"], m["vin"]
    if d["block"] is None or v["block"] is None: return "unclassified (too few archaic calls)"
    oD = np.mean([d["ordinary_african"], d["ordinary_nonafrican"]]); oV = np.mean([v["ordinary_african"], v["ordinary_nonafrican"]])
    if d["block"] <= 0.40 * oD and d["block"] <= 0.5 * v["block"]: return "Denisovan-like" + (" (near letter-for-letter)" if d["block"] <= 0.06 else "")
    if v["block"] <= 0.60 * oV and v["block"] <= 0.5 * d["block"]: return "Neanderthal-like"
    if d["block"] <= 0.70 * oD and d["block"] < v["block"]: return "Denisova-leaning (weak)"
    return "deep branch (neither archaic)"
res = {}; rows = []
for nm in names:
    z = np.load(SL + nm + ".npz"); a = np.load(Y2 + "archaic/%s.npz" % nm); pos = z["pos"]; assert (a["pos"] == pos).all()
    Hall = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]; det = Dt.detect(Hall, pos)
    den = a["den"][det["site_index"]].astype(int); vin = a["vin"][det["site_index"]].astype(int); H = det["H"]; P = det["pos"]; kb = det["L"]
    blocks = []
    for c in Dt.qualifying(det):
        mem = c["members"]; nonm = np.setdiff1d(np.arange(H.shape[1]), mem)
        ordA = rng.choice(np.intersect1d(nonm, np.where(Dt.AFRICANS)[0]), 200, replace=False); ordO = rng.choice(np.intersect1d(nonm, np.where(Dt.G["OutOfAfrica"])[0]), 200, replace=False)
        if "tract_start" in c: span = (P >= c["tract_start"]) & (P <= c["tract_end"]); diag = c["diag_idx"]; span_kb = max(1.0, (c["tract_end"] - c["tract_start"]) / 1e3)
        else: span = np.ones(len(P), bool); diag = np.array([], int); span_kb = kb
        m = block_metrics(H, P, den, vin, mem, span, diag, ordA, ordO, span_kb)
        cls = classify(m)
        for lab in ("den", "vin"):
            for k in ("block", "ordinary_african", "ordinary_nonafrican"):
                v = m[lab][k]; m[lab][k + "_per10kb"] = None if v is None else v * m[lab]["called_per_kb"] * 10
        blocks.append(dict(cluster=c["cluster"], kind=c["kind"], n=c["n"], ratio=c["ratio"], PanAfrican=c["PanAfrican"], OutOfAfrica=c["OutOfAfrica"], Papuan=c["Papuan"], Bougainville=c["Bougainville"], MiddleEast=c["MiddleEast"], tract_kb=c.get("tract_kb"), edge=c.get("touches_window_edge"), metrics=m, verdict=cls))
    res[nm] = dict(window_kb=kb, n_sites=det["S"], arch_called=dict(den=int((den >= 0).sum()), vin=int((vin >= 0).sum())), blocks=blocks)
    for b in blocks:
        d, v = b["metrics"]["den"], b["metrics"]["vin"]
        print("%-13s %-12s n=%3d x%.1f Pan %3.1f%% | Den blk %.3f ordA %.3f ordO %.3f | Vin blk %.3f ordA %.3f ordO %.3f | diag share Den %s Vin %s | %s" % (nm, b["kind"], b["n"], b["ratio"], 100 * b["PanAfrican"][0] / b["PanAfrican"][1], d["block"] or -1, d["ordinary_african"] or -1, d["ordinary_nonafrican"] or -1, v["block"] or -1, v["ordinary_african"] or -1, v["ordinary_nonafrican"] or -1, b["metrics"]["diag_allele_shared"]["den"], b["metrics"]["diag_allele_shared"]["vin"], b["verdict"]), flush=True)
json.dump(res, open(Y2 + "results/stageY2_baseline_block_archaic.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
