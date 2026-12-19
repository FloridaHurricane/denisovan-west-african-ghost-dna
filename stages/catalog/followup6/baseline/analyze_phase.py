import json, numpy as np, sys, collections
sys.path.insert(0, "/workspace/ghost-dna/catalog/followup5/")
F5 = "/workspace/ghost-dna/catalog/followup5/"
src = open(F5 + "summarize5.py").read(); s5 = type(sys)("s5"); exec(src[:src.index("out = {}")], s5.__dict__)
S = np.load(F5 + "maps/strict_mask_hg38_intervals.npz")
def cumfun(ch):
    iv = S[ch]; s = iv[:, 0].astype(np.int64); e = iv[:, 1].astype(np.int64)
    cs = np.concatenate([[0], np.cumsum(e - s)])
    def cum(x):
        i = np.searchsorted(s, x, side="right"); out = cs[i].copy(); j = i - 1; m = j >= 0
        out[m] -= np.maximum(0, e[j[m]] - x[m]); return out
    return cum
CUM = {ch: cumfun(ch) for ch in S.files}
def strict_ok(rep):
    W = np.array([x["w"] for x in rep["windows"]], dtype=np.int64)
    if not len(W): return {}
    A = rep["start"] + W * 17000
    sc = CUM[rep["chr"]](A + 34000) - CUM[rep["chr"]](A)
    return {int(w): bool(c >= 12000) for w, c in zip(W, sc)}
def prep(rep, mode, rule):
    ok = strict_ok(rep) if mode == "M" else {}
    ws = []
    for x in rep["windows"]:
        if mode not in x: continue
        if mode == "M" and not ok.get(x["w"], False): continue
        y = x[mode]
        if rule == "sim" and not y["simrule"]: continue
        ws.append({"w": x["w"], "rate": x.get("rate"), mode: dict(y, type=y["type_cat"], deep=bool(y["dbo10"] >= 20))})
    return dict(rep, windows=ws)
P = json.load(open("results/phase_switch_pyrho_ragsdale_merger_40.json"))["runs"]
out = {}
for p, reps in P.items():
    o = {"mean_obs_switch_per_het": float(np.mean([r["obs_switch_per_het"] for r in reps]))}
    for mode in ("M", "U"):
        rr = [prep(r, mode, "sim") for r in reps]
        s = s5.summarize(rr, mode)
        e = s["per_genome_2.8Gb_reweighted"]
        vals = [y[mode]["dbo10"] for r in rr for y in r["windows"] if y[mode]["f_ooa"] <= 0.015]
        v = np.array(vals)
        o[mode] = {"deep_all": e["deep_all"], "ge_all": e["ge_all"], "ge_den": e["ge_den"], "windows_counted_per_genome": e["windows"],
                   "dbo10": {"n": len(v), "p50": round(float(np.median(v)), 2), "p90": round(float(np.percentile(v, 90)), 2),
                             "p99": round(float(np.percentile(v, 99)), 2), "frac_ge20": round(float((v >= 20).mean()), 4),
                             "frac_ge34.15": round(float((v >= 34.15).mean()), 5)}}
    out[p] = o
    print(p, json.dumps(o))
json.dump(out, open("results/phase_switch_summary.json", "w"), indent=1)
