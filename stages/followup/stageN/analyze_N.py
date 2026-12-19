# Stage N analysis (UNTESTED-HYPOTHESIS WORK): does the Vindija-specific excess of N_out in Africa-private windows also appear with the Altai Neanderthal?
# Targets: San+Mbuti (stage L2 windows, gnomAD HGDP+1KG) and Yoruba (stage I/K windows, 1000 Genomes). Archaics: Altai Neanderthal, Vindija 33.19, Altai Denisovan (all snpAD, Pruefer 2017).
# 1-Mb block jackknife (delete-one block); stratified checks on sites: reference allele, genotype quality, depth, heterozygous calls, common call mask.
import json, os, sys, glob, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageN"); import lib_N as B
N = B.N; SC = B.SC; F = "/workspace/ghost-dna/followup/"
J = json.load(open(SC + "jobs.json")); fin = lambda x: x is not None and np.isfinite(x)
vin_stored = {(w["ch"], w["s0"]): w for w in json.load(open(F + "stageI/results/stageI_real_windows.json"))["windows"]}
I2 = {(w["ch"], w["s0"]): w for w in json.load(open(F + "stageI/results/stageI2_private_split_windows.json"))["windows"] if w.get("i2") == "ok"}
def i2cls(w):
    if w is None: return None
    nan = lambda x: x is None or not np.isfinite(x)
    if w["lwk_minor"] >= 0.01 or (not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] >= 0.02): return "panAfrican"
    if w["lwk_minor"] < 0.01 and not nan(w["sanmbuti_minor"]) and w["sanmbuti_minor"] < 0.01: return "WestAfricaOnly"
    return None
SAN = []; bad = 0
for x in J["san"]:
    d = B.load_san(x)
    if d is None: continue
    bad += (not d["match"]); d["yri_minor"] = x["yri_minor"]; SAN.append(d)
YRI = []; bad_y = 0
for w in J["yri"]:
    d = B.load_yri(w, vin_stored)
    if d is None: continue
    bad_y += (not d["match"]); d["i2"] = i2cls(I2.get((w["ch"], w["s0"]))); YRI.append(d)
XM = os.environ.get("EXCL_MISMATCH") == "1"
if XM: SAN = [d for d in SAN if d["match"]]; YRI = [d for d in YRI if d["match"]]
print("San windows", len(SAN), "clade-split mismatches", bad, "| Yoruba private windows", len(YRI), "mismatches", bad_y, flush=True)
# depth reference for 'dp_mid' (median depth of each archaic over all diagnostic sites of the private windows)
def med(rows, tg):
    v = np.concatenate([d[tg]["dp"][d[tg]["a"] >= 0] for d in rows if tg in d]); return float(np.median(v)) if len(v) else np.nan
DPM = {"san": {tg: med([d for d in SAN if d["set"] == "private"], tg) for tg in ("alt", "vin", "den")}, "yri": {tg: med(YRI, tg) for tg in ("alt", "den")}}
def selector(name, d, tg, tags, dpm):
    k = len(d["kind"]); T = np.ones(k, bool)
    if name == "all": return None
    if name == "derived_is_ref": return d["dref"]
    if name == "derived_is_alt": return ~d["dref"]
    if name == "gq>=100": return d[tg]["gq"] >= 100
    if name == "gq>=150": return d[tg]["gq"] >= 150
    if name == "dp_mid": return (d[tg]["dp"] >= 0.5 * dpm[tg]) & (d[tg]["dp"] <= 1.5 * dpm[tg])
    if name == "hom_only": return d[tg]["a"] != 1
    if name == "common_mask":
        for t in tags: T &= d[t]["a"] >= 0
        return T
    if name == "strict":
        for t in tags: T &= d[t]["a"] >= 0
        return T & (d[tg]["a"] != 1) & (d[tg]["gq"] >= 100) & (d[tg]["dp"] >= 0.5 * dpm[tg]) & (d[tg]["dp"] <= 1.5 * dpm[tg])
    raise KeyError(name)
SEL = ["all", "derived_is_ref", "derived_is_alt", "gq>=100", "gq>=150", "dp_mid", "hom_only", "common_mask", "strict"]
def per_window(rows, tags, sel, dpm):
    C = {}
    for tg in tags:
        a = []
        for d in rows:
            if tg == "vin" and "vin" not in d:
                c = B.counts(d, "vin") if sel == "all" else None
            else:
                s = selector(sel, d, tg, [t for t in tags if t in d], dpm); c = B.counts(d, tg, s)
            a.append(np.full(3, np.nan) if c is None else c.astype(float))
        C[tg] = np.array(a)
    return C
def jk(rows, tags, sel, dpm, blockf=lambda d: (d["ch"], d["s0"] // 1000000)):
    C = per_window(rows, tags, sel, dpm); tags = [t for t in tags if np.isfinite(C[t]).all()]
    if len(rows) < 3 or not tags: return dict(n=len(rows))
    keys = [blockf(d) for d in rows]; ub = sorted(set(keys)); nb = len(ub); bi = np.array([ub.index(k) for k in keys])
    def vec(Ctot):
        o = {}
        for t in tags: A, R = B.AR(Ctot[t]); o[t] = (A, R)
        return o
    tot = {t: C[t].sum(0) for t in tags}; est = vec(tot); reps = []
    for b in range(nb):
        m = bi != b; reps.append(vec({t: C[t][m].sum(0) for t in tags}))
    def se(f):
        v = np.array([f(r) for r in reps]); return float(np.sqrt((nb - 1) / nb * ((v - v.mean()) ** 2).sum())) if nb >= 3 else float("nan")
    out = dict(n=len(rows), blocks=nb, tags=tags)
    for t in tags:
        A, R = est[t]; sA = se(lambda r: r[t][0]); sR = se(lambda r: r[t][1])
        out[t] = dict(A=A, A_ci=[A - 1.96 * sA, A + 1.96 * sA], R=R, R_ci=[R - 1.96 * sR, R + 1.96 * sR], N_out=int(tot[t][0]), N_in=int(tot[t][1]), N_H=int(tot[t][2]), A_se=sA)
    for t1, t2 in (("alt", "den"), ("alt", "vin"), ("vin", "den")):
        if t1 in tags and t2 in tags:
            dA = est[t1][0] - est[t2][0]; sA = se(lambda r: r[t1][0] - r[t2][0]); dR = est[t1][1] - est[t2][1]; sR = se(lambda r: r[t1][1] - r[t2][1])
            out["%s_minus_%s" % (t1, t2)] = dict(dA=dA, dA_ci=[dA - 1.96 * sA, dA + 1.96 * sA], dR=dR, dR_ci=[dR - 1.96 * sR, dR + 1.96 * sR])
    return out
res = dict(windows=dict(san=len(SAN), yri_private=len(YRI), mismatch_san=bad, mismatch_yri=bad_y), dp_median=DPM, san={}, yri={}, callrate={})
sets_san = {"TRACE_shared_all6": [d for d in SAN if d["set"] == "TRACE"], "scan_shared": [d for d in SAN if d["set"] == "shared"], "scan_private": [d for d in SAN if d["set"] == "private"]}
sets_san["private_present_in_YRI"] = [d for d in sets_san["scan_private"] if fin(d["yri_minor"]) and d["yri_minor"] >= 0.02]
sets_san["private_absent_in_YRI"] = [d for d in sets_san["scan_private"] if fin(d["yri_minor"]) and d["yri_minor"] < 0.01]
sets_yri = {"yoruba_private": YRI, "yoruba_private_panAfrican": [d for d in YRI if d["i2"] == "panAfrican"], "yoruba_private_WestAfricaOnly": [d for d in YRI if d["i2"] == "WestAfricaOnly"]}
for nm, rows in sets_san.items():
    tags = ["alt", "vin", "den"] if nm not in ("TRACE_shared_all6", "scan_shared") else ["alt"]
    res["san"][nm] = {"all": jk(rows, tags, "all", DPM["san"])}
    if nm in ("scan_private",):
        for s in SEL[1:]: res["san"][nm][s] = jk(rows, tags, s, DPM["san"])
for nm, rows in sets_yri.items():
    tags = ["alt", "vin", "den"]
    res["yri"][nm] = {"all": jk(rows, tags, "all", DPM["yri"])}
    if nm == "yoruba_private":
        for s in SEL[1:]:
            tg2 = ["alt", "den"]; res["yri"][nm][s] = jk(rows, tg2, s, DPM["yri"])
# divergence tertiles (reference-bias / depth-of-clade gradient) and derived-call rates by site class
def terc(rows):
    v = np.array([d["dxy"] for d in rows]); q = np.percentile(v, [33.3, 66.7]); return [[d for d in rows if d["dxy"] <= q[0]], [d for d in rows if q[0] < d["dxy"] <= q[1]], [d for d in rows if d["dxy"] > q[1]]], [float(x) for x in q]
res["dxy_terciles"] = {}
for tgt, rows, tags, dpm in (("san_private", sets_san["scan_private"], ["alt", "vin", "den"], DPM["san"]), ("yri_private", YRI, ["alt", "vin", "den"], DPM["yri"])):
    T3, q = terc(rows); res["dxy_terciles"][tgt] = dict(cut=q, **{n_: jk(g, tags, "all", dpm) for n_, g in zip(("low", "mid", "high"), T3)})
def rates(rows, tags):
    o = {}
    for t in tags:
        for kn, kk in (("major_derived_sites", 1), ("minor_derived_sites", 2)):
            for rn, rr in (("derived_is_REF", True), ("derived_is_ALT", False)):
                num = den_ = 0
                for d in rows:
                    if t not in d: continue
                    m = (d["kind"] == kk) & (d["dref"] == rr) & (d[t]["a"] >= 0); num += int((d[t]["a"][m] >= 1).sum()); den_ += int(m.sum())
                o["%s|%s|%s" % (t, kn, rn)] = dict(n_called=den_, archaic_derived_rate=num / max(den_, 1))
    return o
res["derived_rate_by_class"] = dict(san_private=rates(sets_san["scan_private"], ["alt", "vin", "den"]), yri_private=rates(YRI, ["alt", "den"]))
# call rates / genotype summaries on the diagnostic sites of the private windows
def cr(rows, tags):
    o = {}
    for t in tags:
        if not any(t in d for d in rows): continue
        a = np.concatenate([d[t]["a"] for d in rows if t in d]); c = a >= 0
        o[t] = dict(n_sites=int(len(a)), called=float(c.mean()), derived_given_called=float((a[c] >= 1).mean()), het_given_called=float((a[c] == 1).mean()), hom_derived_given_called=float((a[c] == 2).mean()),
                    mean_gq=float(np.mean(np.concatenate([d[t]["gq"][d[t]["a"] >= 0] for d in rows if t in d]))), mean_dp=float(np.mean(np.concatenate([d[t]["dp"][d[t]["a"] >= 0] for d in rows if t in d]))))
    return o
res["callrate"]["san_private"] = cr(sets_san["scan_private"], ["alt", "vin", "den"]); res["callrate"]["san_TRACE"] = cr(sets_san["TRACE_shared_all6"], ["alt"]); res["callrate"]["san_shared"] = cr(sets_san["scan_shared"], ["alt"])
res["callrate"]["yri_private"] = cr(YRI, ["alt", "den"])
# identical call masks? fraction of diagnostic sites called in one archaic but not another
def maskdiff(rows, tags):
    o = {}
    for i, t1 in enumerate(tags):
        for t2 in tags[i + 1:]:
            a = np.concatenate([d[t1]["a"] >= 0 for d in rows]); b = np.concatenate([d[t2]["a"] >= 0 for d in rows]); o["%s_vs_%s" % (t1, t2)] = dict(only_first=int((a & ~b).sum()), only_second=int((~a & b).sum()), both=int((a & b).sum()))
    return o
res["maskdiff"] = dict(san_private=maskdiff(sets_san["scan_private"], ["alt", "vin", "den"]), yri_private=maskdiff(YRI, ["alt", "den"]))
json.dump(res, open(N + "results/stageN_altai%s.json" % ("_exclmismatch" if XM else ""), "w"), indent=1, default=float)
def show(tag, v):
    if v.get("n", 0) < 3 or "tags" not in v: print(tag, "n", v.get("n")); return
    s = "%-34s n %3d blk %3d" % (tag, v["n"], v["blocks"])
    for t in v["tags"]: s += " | %s A %+.2f [%+.2f,%+.2f] R %.2f" % (t, v[t]["A"], *v[t]["A_ci"], v[t]["R"])
    for k in ("alt_minus_den", "alt_minus_vin", "vin_minus_den"):
        if k in v: s += " | %s %+.2f [%+.2f,%+.2f]" % (k.replace("_minus_", "-"), v[k]["dA"], *v[k]["dA_ci"])
    print(s)
for tg, S in (("SAN/MBUTI", res["san"]), ("YORUBA", res["yri"])):
    for nm, d in S.items():
        for s, v in d.items(): show("%s %s [%s]" % (tg, nm, s), v)
for tgt, v in res["dxy_terciles"].items():
    for n_ in ("low", "mid", "high"): show("%s dxy-tercile %s" % (tgt, n_), v[n_])
for tgt, v in res["derived_rate_by_class"].items():
    print(tgt, {k_: (x["n_called"], round(x["archaic_derived_rate"], 3)) for k_, x in v.items()})
print(json.dumps({k: {t: {kk: round(vv, 3) for kk, vv in x.items()} for t, x in v.items()} for k, v in res["callrate"].items()})); print(json.dumps(res["maskdiff"])); print(DPM)
