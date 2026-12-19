# Stage J analysis (UNTESTED-HYPOTHESIS WORK): hmmix call fractions, overlap with TRACE shared_all6 and stage I windows, and calibration sims.
import json, glob, os, numpy as np
J = "/workspace/ghost-dna/followup/stageJ/"; I = "/workspace/ghost-dna/followup/stageI/"; SC = J + "scratch/"
CHL = {"15": 102531392, "16": 90354753, "20": 63025520, "21": 48129895}
cb = {}
for ch, n in CHL.items():
    m = np.zeros(n // 1000 + 1, bool)
    for f in glob.glob(SC + "reg/%s_*.npz" % ch): m[np.load(f)["pos"] // 1000] = True
    cb["chr" + ch] = m
CALL = sum(v.sum() for v in cb.values()) * 1000
def cover(seg, haps):
    C = {c: np.zeros(len(v), np.int16) for c, v in cb.items()}
    for h, c, s, e, p in seg:
        if h in haps: C[c][s // 1000:(e + 999) // 1000] += 1
    return C
def setfrac(C, ivs):
    b = [C["chr" + ch][s // 1000:(e + 999) // 1000] for ch, s, e in ivs if "chr" + ch in C]; b = [x for x in b if len(x)]
    if not b: return dict(n=0)
    a = np.concatenate(b); return dict(n=len(b), kb=int(len(a)), frac_any=float((a > 0).mean()), mean_haps=float(a.mean()))
S = [(l.split("\t")[0][3:], int(l.split("\t")[1]), int(l.split("\t")[2])) for l in open("/workspace/ghost-dna/followup/stageE/results/S_units_confidence.tsv") if l.startswith("chr") and l.split("\t")[1].isdigit()]
R = json.load(open(I + "results/stageI_real_windows.json")); pig = R["pi_genome"]; rows = R["windows"]; thr = np.percentile([r["dxy"] / pig for r in rows if r["cls"] == "X"], 50)
win = lambda c: [(r["ch"], r["s0"], r["s0"] + 10000) for r in rows if c(r)]
sets = {"TRACE_shared_all6_units": S, "stageI_scan_all": win(lambda r: r["cls"] == "X"),
        "stageI_private_q50": win(lambda r: r["cls"] == "X" and r["minor_nonafr"] < 0.01 and r["dxy"] / pig >= thr),
        "stageI_shared_q50": win(lambda r: r["cls"] == "X" and r["minor_nonafr"] >= 0.02 and r["dxy"] / pig >= thr)}
if os.path.exists(I + "results/stageI2_private_split.json"):
    sp = json.load(open(I + "results/stageI2_private_split.json"))
    for k in ("panAfrican", "WestAfricaOnly"): sets["stageI_private_" + k] = [tuple(x) for x in sp["windows_" + k]]
out = {"callable_Mb": CALL / 1e6, "real": {}}
for tag in ("NA", "NA_LWK"):
    f = J + "results/stageJ_real_segments_%s.json" % tag
    if not os.path.exists(f): continue
    D = json.load(open(f)); seg = D["segments"]; d = {}
    for pop, haps in (("YRI", range(0, 20)), ("GWD", range(20, 40))):
        bp = np.array([sum(e - s for h, c, s, e, p in seg if h == hh) for hh in haps]); L = np.array([e - s for h, c, s, e, p in seg if h in haps])
        C = cover(seg, set(haps)); gen = dict(frac_any=float(np.mean(np.concatenate([(v > 0) for c, v in C.items()])[np.concatenate([cb[c] for c in C])])), mean_haps=float(np.mean(np.concatenate([v for v in C.values()])[np.concatenate([cb[c] for c in C])])))
        d[pop] = dict(frac_per_hap_mean=float(bp.mean() / CALL), frac_per_hap_sd=float(bp.std() / CALL), n_segments=int(len(L)), seg_len_median_kb=float(np.median(L) / 1e3) if len(L) else 0, seg_len_mean_kb=float(L.mean() / 1e3) if len(L) else 0,
                      genome=gen, sets={k: setfrac(C, v) for k, v in sets.items()})
        for k, v in d[pop]["sets"].items():
            if v.get("n"): v["enrich_mean_haps"] = v["mean_haps"] / max(gen["mean_haps"], 1e-9); v["enrich_any"] = v["frac_any"] / max(gen["frac_any"], 1e-9)
    d["params_mean"] = {"emissions": np.mean([p["emissions"] for p in D["params"]], 0).tolist(), "transitions": np.mean([p["transitions"] for p in D["params"]], 0).tolist()}
    out["real"][tag] = d
out["sims"] = {}
for m in ("N_base", "A1_Ragsdale2023_merger", "COUS", "G450"):
    f = SC + "simJ/seg_%s.json" % m
    if not os.path.exists(f): continue
    D = json.load(open(f)); Z = np.load(SC + "simJ/%s.npz" % m); seg = D["segments"]; nch = len([k for k in Z.files if k.endswith("_pos")]); tot = nch * 5e6 * 20
    called = sum(e - s for h, c, s, e, p in seg); tp_g = tp_n = 0; truth_g = truth_n = 0; vin_in = [0, 0]; vin_out = [0, 0]
    for k in range(1, nch + 1):
        c = "chr%d" % k; gh = json.loads(str(Z[c + "_ghost"])); ne = json.loads(str(Z[c + "_nea"])); pos = Z[c + "_pos"]; T = Z[c + "_T"]; o = Z[c + "_out"]; v = Z[c + "_vin"]
        for h in range(20):
            sg = [(s, e) for hh, cc, s, e, p in seg if hh == h and cc == c]
            def ov(A, B): return sum(max(0, min(b, y) - max(a, x)) for a, b in A for x, y in B)
            tp_g += ov(sg, gh[h]); tp_n += ov(sg, ne[h]); truth_g += sum(y - x for x, y in gh[h]); truth_n += sum(y - x for x, y in ne[h])
            pv = (T[:, h] == 1) & ~o; inn = np.zeros(len(pos), bool)
            for s, e in sg: inn |= (pos >= s) & (pos < e)
            vin_in[0] += int((pv & inn & (v > 0)).sum()); vin_in[1] += int((pv & inn).sum()); vin_out[0] += int((pv & ~inn & (v > 0)).sum()); vin_out[1] += int((pv & ~inn).sum())
    out["sims"][m] = dict(Mb=nch * 5, frac_called=called / tot, precision_ghost=tp_g / max(called, 1), recall_ghost=tp_g / max(truth_g, 1), ghost_frac_true=truth_g / tot,
                          precision_nea=tp_n / max(called, 1), recall_nea=tp_n / max(truth_n, 1), nea_frac_true=truth_n / tot,
                          vindija_share_private_in_calls=vin_in[0] / max(vin_in[1], 1), vindija_share_private_outside=vin_out[0] / max(vin_out[1], 1), n_segments=len(seg))
json.dump(out, open(J + "results/stageJ_hmmix.json", "w"), indent=1)
for tag, d in out["real"].items():
    for pop in ("YRI", "GWD"):
        x = d[pop]; print(tag, pop, "frac/hap %.4f (sd %.4f) segs %d medlen %.0f kb | genome any %.3f" % (x["frac_per_hap_mean"], x["frac_per_hap_sd"], x["n_segments"], x["seg_len_median_kb"], x["genome"]["frac_any"]))
        for k, v in x["sets"].items():
            if v.get("n"): print("    %-32s n %3d any %.3f (x%.2f) meanhaps x%.2f" % (k, v["n"], v["frac_any"], v["enrich_any"], v["enrich_mean_haps"]))
for m, v in out["sims"].items(): print("SIM", m, {k: round(x, 4) if isinstance(x, float) else x for k, x in v.items()})
