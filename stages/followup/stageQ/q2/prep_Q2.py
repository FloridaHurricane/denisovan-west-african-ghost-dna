# Stage N prep (UNTESTED-HYPOTHESIS WORK): window job lists. San/Mbuti-target windows = stage L2 selected windows; Yoruba-target windows = stage I/K kept (depth >= q50) Africa-private 10-kb windows.
import json, numpy as np
F = "/workspace/ghost-dna/followup/"; N = F + "stageQ/q2/"
W = json.load(open(F + "stageL2/results/stageL2_windows_selected.json"))["selected"]
order = {"private": 0, "TRACE": 1, "shared": 2}
san = sorted(W, key=lambda x: (order[x["set"]], x["ch"], x["s0"]))
D = json.load(open(F + "stageI/results/stageI_real_windows.json")); Wd = D["windows"]; pig = D["pi_genome"]
dep = np.array([w["dxy"] / pig for w in Wd]); q50 = np.percentile(dep[[w["cls"] == "X" for w in Wd]], 50)
yri = [w for w, x in zip(Wd, dep) if x >= q50 and w["cls"] == "X" and w["minor_nonafr"] == w["minor_nonafr"] and w["minor_nonafr"] < 0.01]
yri_all_keep = [w for w, x in zip(Wd, dep) if x >= q50]
json.dump(dict(san=san, yri=yri, q50=q50, yri_keep_all=yri_all_keep), open(N + "scratch/jobs.json", "w"))
print(len(san), {s: sum(1 for x in san if x["set"] == s) for s in order}, "yri private", len(yri), "yri kept all", len(yri_all_keep))
