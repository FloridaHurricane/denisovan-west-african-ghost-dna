import sys, csv, json, numpy as np
sys.path.insert(0, "."); sys.path.insert(0, "/workspace/ghost-dna/catalog/ape_check")
import tractlib as T
from groups import define_groups
DO = "/workspace/ghost-dna/catalog/denisovan_origin/"
samples = json.load(open(DO + "windows/samples.json")); ns = len(samples)
Y = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
meta = {}
for l in list(open(Y + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t"); meta[t[0]] = t[8]
    if "." in t[1]: meta[t[1].split(".", 1)[1]] = t[8]
ped = {}
for l in list(open(Y + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = t[6]
afr_s = np.array([(meta[s] == "AFRICA") if s in meta else (ped.get(s) == "AFR") for s in samples]); afr_h = np.repeat(afr_s, 2)
ref = {r["id"]: r for r in csv.DictReader(open("../traits_and_two_waves/two_waves_lengths_34.tsv"), delimiter="\t")}
apc = {r["id"]: r for r in csv.DictReader(open("../ape_check/ape_check_34.tsv"), delimiter="\t")}
out = []
for nm, rr in ref.items():
    w = dict(np.load(DO + "windows/%s.npz" % nm)); c = dict(np.load(DO + "scratch/step34/core_%s.npz" % nm))
    ch = str(w["ch"]); b = int(w["b38"]); e = int(w["e38"])
    Hall = np.unpackbits(w["H"], axis=1)[:, :2 * ns]
    res = T.tract(w["pos"], w["ref"], w["alt"], Hall, c["blk_full"], c["ord_full"], b, e)
    rec = res[0]
    # PCA-only groups (define_groups), for the sensitivity comparison used on the 134
    core = (w["pos"] >= b) & (w["pos"] <= e)
    Ha = Hall[:, afr_h].astype(np.int8)
    g = define_groups(Ha[core], float(apc[nm]["f_blk_afr_catalog"]))
    ai = np.where(afr_h)[0]
    bf = np.zeros(Hall.shape[1], bool); bf[ai[g["blk"]]] = True
    of = np.zeros(Hall.shape[1], bool); of[ai[g["ord"]]] = True
    res2 = T.tract(w["pos"], w["ref"], w["alt"], Hall, bf, of, b, e)
    jac = (bf & c["blk_full"]).sum() / max(1, (bf | c["blk_full"]).sum())
    out.append((nm[16:], rr["length_kb"], rec["length_kb"], rec["midpoint_length_kb"], rr["midpoint_length_kb"], res2[0]["length_kb"] if res2 else None, round(jac, 3), apc[nm].get("group", "")))
bad = 0
for o in out:
    flag = "" if float(o[1]) == float(o[2]) else " MISMATCH"
    bad += bool(flag)
    print(*o, flag)
print("mismatches", bad)
