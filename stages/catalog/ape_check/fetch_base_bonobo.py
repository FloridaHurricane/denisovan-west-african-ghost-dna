#!/usr/bin/env python3
"""Fetch the same 60 Stage Z9 baseline windows used in followup2 (seed 20261217) to get a human-bonobo baseline."""
import json, os, numpy as np, importlib.util
spec = importlib.util.spec_from_file_location("f", "/workspace/ghost-dna/catalog/ape_check/fetch_epo.py")
# reuse functions without running fetch: load definitions only
src = open("/workspace/ghost-dna/catalog/ape_check/fetch_epo.py").read().split("rows = [")[0]
ns_ = {}; exec(src, ns_)
base = [json.loads(l) for l in open("/workspace/ghost-dna/followup/stageZ9/results/baseline_360.jsonl") if l.strip()]
base = [r for r in base if r.get("status") == "ok" and r.get("d_hc", 0) > 0]
rng = np.random.default_rng(20261217)
pick = [base[i] for i in sorted(rng.choice(len(base), min(60, len(base)), replace=False))]
os.makedirs("/workspace/ghost-dna/catalog/ape_check/epo_base", exist_ok=True)
for r in pick:
    out = "/workspace/ghost-dna/catalog/ape_check/epo_base/%s.npz" % r["name"]
    if os.path.exists(out): continue
    a = ns_["epo"](str(r["ch"]), int(r["b38"]), int(r["e38"]), "epo_base_" + r["name"])
    np.savez_compressed(out, **a)
    print(r["name"], "bytes %.2f MB" % (ns_["used"]() / 1e6), flush=True)
print("done")
