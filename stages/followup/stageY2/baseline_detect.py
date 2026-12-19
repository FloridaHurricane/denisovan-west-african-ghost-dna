import sys, json, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt
Y2 = "/workspace/ghost-dna/followup/stageY2/"; SC = Y2 + "scratch/reg/"
W = json.load(open(Y2 + "results/baseline_windows.json"))["chosen"]; out = {}
def summ(det):
    q = Dt.qualifying(det); a = [c for c in q if c["kind"] == "African-only"]; na = [c for c in q if c["kind"] == "non-African"]
    best = max(a, key=lambda c: c["ratio"]) if a else None
    return dict(S=det["S"], L=det["L"], n_ge8=det.get("n_clusters_ge8", 0), n_qual=len(q), n_afr_only=len(a), n_nonafr=len(na),
        best_afr=None if best is None else dict(cluster=best["cluster"], n=best["n"], ratio=best["ratio"], pan=best["PanAfrican"], ooa=best["OutOfAfrica"], tract_kb=best.get("tract_kb"), diag=best.get("n_diag_sites"), edge=best.get("touches_window_edge")),
        max_ratio_afr=max([c["ratio"] for c in det["clusters"] if c["kind"] == "African-only" and c["n"] <= 700], default=None))
for w in W:
    z = np.load(SC + w["name"] + ".npz"); pos = z["pos"]; Hall = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]
    out[w["name"]] = dict(summ(Dt.detect(Hall, pos)), ch=w["ch"], b38=w["b38"])
# drivers: same detector on the same 40-kb central piece (for a fair size match) and on the full stored window
loci = json.load(open("/workspace/ghost-dna/followup/stageY/results/loci.json")); dr = {}
SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
import os
for l in loci:
    if not os.path.exists(SL + l["name"] + ".npz"): print("skip", l["name"]); continue
    z = np.load(SL + l["name"] + ".npz"); pos = z["pos"]; Hall = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]
    dr[l["name"]] = dict(full=summ(Dt.detect(Hall, pos)), keys=[k for k in l.keys()][:12])
json.dump(dict(baseline=out, drivers=dr), open(Y2 + "results/baseline_detect.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
nq = sum(1 for v in out.values() if v["n_afr_only"] > 0); print("windows", len(out), "with >=1 qualifying African-only block:", nq, "| any qualifying:", sum(1 for v in out.values() if v["n_qual"] > 0))
print("median sites", np.median([v["S"] for v in out.values()]), "median L kb", np.median([v["L"] for v in out.values()]))
for k, v in out.items():
    b = v["best_afr"]; print(k, "S", v["S"], "nq", v["n_qual"], "afr", v["n_afr_only"], "nonafr", v["n_nonafr"], "maxR_afr", None if v["max_ratio_afr"] is None else round(v["max_ratio_afr"], 2), "" if b is None else "best n=%d x%.1f Pan %s OOA %s tract %.1f diag %s" % (b["n"], b["ratio"], b["pan"], b["ooa"], b["tract_kb"] or -1, b["diag"]))
print("DRIVERS"); 
for k, v in dr.items(): f = v["full"]; print(k, "S", f["S"], "L", round(f["L"]), "nq", f["n_qual"], "afr", f["n_afr_only"], "nonafr", f["n_nonafr"], "maxR_afr", f["max_ratio_afr"] and round(f["max_ratio_afr"], 2)); 
