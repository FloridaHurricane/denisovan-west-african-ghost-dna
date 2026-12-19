import json, sys, resource
sys.dont_write_bytecode = True
src = open("/workspace/ghost-dna/catalog/followup6/summarize_gc.py").read()
src = src[:src.index("RUNS = [")]
ns = {"__name__": "x"}; exec(src, ns)
import numpy as np
out = {}
for key, fn in (("cousins_fullGC", "/workspace/ghost-dna/catalog/followup6/results/rescore_pyrho_yri_gcfull_cousins2025_structured_split1.5Ma_merge290ka_80_20_600.json"),
                 ("cousins_noGC", "/workspace/ghost-dna/catalog/followup5/results/rescore_pyrho_yri_cousins2025_structured_split1.5Ma_merge290ka_80_20_600.json")):
    D = json.load(open(fn)); model = list(D)[0]; v = D[model]
    s_strict = ns["s5"].summarize([ns["prep"](r) for r in v["reps"]], "M")
    s_M = ns["s5"].summarize(v["reps"], "M", "type_cat")
    s_U = ns["s5"].summarize(v["reps"], "U", "type_cat")
    d = ns["dbo_stats"](v["reps"])
    # unstrict M dbo percentiles
    vals = [x["M"]["dbo10"] for r in v["reps"] for x in r["windows"] if "M" in x and x["M"]["simrule"]]
    vals = np.array(vals)
    out[key] = dict(gc=v.get("gc"), n_reps=v["n_reps"], strict=s_strict, M=s_M, U=s_U, dbo_strict=d,
                    dbo_M=dict(n=len(vals), p50=round(float(np.percentile(vals,50)),2), p90=round(float(np.percentile(vals,90)),2), p99=round(float(np.percentile(vals,99)),2), max=round(float(vals.max()),2)))
    del D
json.dump(out, open("/workspace/ghost-dna/catalog/denisovan_origin/trees/run1_cousins_fullGC_summary.json", "w"), indent=1)
for k, o in out.items():
    for m in ("strict", "M", "U"):
        s = o[m]; e = s["per_genome_2.8Gb_reweighted"]; se = s["per_genome_se"]
        print(k, m, "deep_all %.1f" % e["deep_all"], "deep D/N/nei/both %.1f/%.1f/%.1f/%.1f" % (e["deep_den"], e["deep_nea"], e["deep_neither"], e["deep_both"]),
              "| ge_all %.1f+-%.1f ge_den %.2f+-%.2f ge D/N/nei/both %.1f/%.1f/%.1f/%.1f" % (e["ge_all"], se["ge_all"], e["ge_den"], se["ge_den"], e["ge_den"], e["ge_nea"], e["ge_neither"], e["ge_both"]), "f1015 %.2f" % e["ge_den_f1015"], "max %.2f" % s["max_dbo10_africa_only"])
    print(k, "dbo strict", o["dbo_strict"]); print(k, "dbo M", o["dbo_M"])
print("maxrss MB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
