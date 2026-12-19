import sys, json
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import ylib2 as Z
D = json.load(open(Z.Y2 + "results/baseline_detect.json"))["baseline"]
todo = [k for k, v in D.items() if v["n_afr_only"] > 0]
print("windows to fetch archaic for:", len(todo))
est = {k: Z.arch_est(k) for k in todo}; tot = sum(sum(v.values()) for v in est.values()); print("estimated archaic MB: %.1f" % (tot / 1e6), "used so far %.1f" % Z.used_mb(), flush=True)
assert Z.used_mb() + tot / 1e6 < 150
for k in todo:
    u = Z.used_mb(); print(k, Z.fetch_arch(k)[1], "%.2f MB" % (Z.used_mb() - u), "total %.1f" % Z.used_mb(), flush=True)
