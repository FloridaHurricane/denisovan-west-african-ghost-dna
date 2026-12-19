#!/usr/bin/env python3
"""GD-62 Step 1 (shared new changes + Africa-vs-Altai-Denisovan split-time clock) and Step 2 (scissors test)
for the 34 Denisovan-looking African stretches. UNTESTED HYPOTHESIS WORK. Single-threaded."""
import csv, json, sys, os, numpy as np, pyBigWig
sys.path.insert(0, "/workspace/ghost-dna/catalog/ape_check")
from groups import define_groups
G = "/workspace/ghost-dna/"; O = G + "catalog/denisovan_origin/"; A = G + "catalog/ape_check/"
CODE = {"A": 65, "C": 67, "G": 71, "T": 84}
FOSSIL_DEN_MA = 0.065 / 2
apc = {r["id"]: r for r in csv.DictReader(open(A + "ape_check_34.tsv"), delimiter="\t")}
t2 = {}
for l in open(G + "catalog/results/tier2_verified.jsonl"):
    j = json.loads(l); t2[j["id"]] = j
samples = json.load(open(O + "windows/samples.json")); ns = len(samples)
Y = G + "followup/stageY/haplotype_slices/"
meta = {}
for l in list(open(Y + "hgdp_meta.txt"))[1:]:
    t = l.rstrip("\n").split("\t"); meta[t[0]] = t[8]
    if "." in t[1]: meta[t[1].split(".", 1)[1]] = t[8]
ped = {}
for l in list(open(Y + "ped.txt"))[1:]:
    t = l.split(); ped[t[1]] = t[6]
afr_s = np.array([(meta[s] == "AFRICA") if s in meta else (ped.get(s) == "AFR") for s in samples]); afr_h = np.repeat(afr_s, 2)
bw = pyBigWig.open(G + "catalog/followup5/maps/decode2019_recombAvg_hg38.bw")

def anc_consensus(z):
    c, g, o = z["C"], z["G"], z["O"]; anc = np.zeros(len(c), np.uint8)
    m = (c > 0) & ((c == g) | (c == o)); anc[m] = c[m]
    m = (anc == 0) & (g > 0) & (g == o); anc[m] = g[m]
    m = (anc == 0) & (c > 0) & (g == 0) & (o == 0); anc[m] = c[m]
    return anc

def map19to38(p19, bb):
    out = np.full(len(p19), -1, np.int64)
    for tp, qp, sz in bb:
        m = (p19 >= tp + 1) & (p19 <= tp + sz)
        out[m] = qp + (p19[m] - tp)
    return out

def is_cpg(H, i):
    if i < 0 or i >= len(H): return False
    b = H[i]
    if b == 67 and i + 1 < len(H) and H[i + 1] == 71: return True
    if b == 71 and i - 1 >= 0 and H[i - 1] == 67: return True
    return False

def tv(a, b):
    pur = {65, 71}
    return (a in pur) != (b in pur)

def ctmismatch(a, b):
    return {a, b} in ({67, 84}, {71, 65})

def load(nm):
    w = dict(np.load(O + "windows/%s.npz" % nm))
    H = np.unpackbits(w["H"], axis=1)[:, :2 * ns][:, afr_h].astype(np.int8)
    return w, H

GROUP_NOTE = {}
def _pcs(Hc):
    af = Hc.mean(1); priv = (af >= 0.025) & (af <= 0.975)
    P = Hc[priv].astype(np.float32); Pc = P - P.mean(1, keepdims=True)
    U, S, Vt = np.linalg.svd(Pc, full_matrices=False)
    return Vt
def groups_core(nm, w, H):
    """African deep (blk) vs ordinary (ord) copies, as in the ape check. If the PCA block is NOT closer to the
    Altai Denisovan than ordinary copies are (multi-cluster loci), pick the deep PC-extreme cluster (top 3 PCs,
    both sides, size = catalog block frequency) that is far from ordinary copies and closest to Denisovan."""
    b, e = int(w["b38"]), int(w["e38"])
    core = (w["pos"] >= b) & (w["pos"] <= e)
    fexp = float(apc[nm]["f_blk_afr_catalog"])
    g = define_groups(H[core], fexp)
    dn = w["den_n"][core].astype(int); ok = dn >= 0
    Hc = H[core].astype(np.float32)
    mis = np.abs(Hc[ok] - dn[ok][:, None] / 2.0).mean(0)
    note = "PCA block (ape-check method)"
    weak = np.median(mis[g["blk"]]) > 0.7 * np.median(mis[g["ord"]])
    if np.median(mis[g["blk"]]) >= np.median(mis[g["ord"]]) or weak:
        Vt = _pcs(Hc); maj = Hc[:, g["ord"]].mean(1); dmaj = np.abs(Hc - maj[:, None]).mean(0)
        best = None
        for k in range(3):
            for side in (1, -1):
                s = Vt[k] * side; m = s >= np.quantile(s, 1 - fexp)
                if np.median(dmaj[m]) < 2.0 * np.median(dmaj[g["ord"]]) + 0.03 and not (np.median(dmaj[m]) >= 1.8 * np.median(dmaj[g["ord"]]) and np.median(mis[m]) < 0.5 * np.median(mis[g["ord"]])): continue
                v = np.median(mis[m])
                if best is None or v < best[0]: best = (v, m)
        if best is not None and best[0] > 0.7 * np.median(mis[g["ord"]]):
            # no PC-extreme cluster is clearly Denisovan-closer: look for a tight Denisovan-like haplotype cluster
            # (mismatch-to-Denisovan histogram gap) whose size is near the catalog block frequency
            hcnt, hedges = np.histogram(mis, bins=np.arange(0, 0.30, 0.005))
            order = np.argsort(mis); srt = mis[order]
            gaps = np.diff(srt)
            cand = None
            for gi in np.argsort(gaps)[::-1][:6]:
                nlow = gi + 1; frac = nlow / len(mis)
                if 0.4 * fexp <= frac <= 2.0 * fexp and gaps[gi] >= 0.008:
                    cand = order[:nlow]; break
            if cand is not None:
                m = np.zeros(len(mis), bool); m[cand] = True
                maj = Hc[:, g["ord"]].mean(1); dmaj = np.abs(Hc - maj[:, None]).mean(0)
                best = (float(np.median(mis[m])), m)
                note_extra = "tight Denisovan-like cluster"
            else:
                best = None
        if best is not None:
            m = best[1]; ordi = dmaj <= np.quantile(dmaj, 0.5)
            ordi = ordi & ~m
            g = dict(blk=m, ord=ordi, f_blk=float(m.mean()), flip=-1, thr=-1, freq_err=abs(float(m.mean()) - fexp))
            note = "redefined: PCA block was not the Denisovan-matching cluster; used " + ("a tight Denisovan-like haplotype cluster" if "note_extra" in dir() else "the deep PC-extreme cluster closest to Denisovan")
    GROUP_NOTE[nm] = note
    return g, core

def den_arrays(w, L, b0):
    p38 = map19to38(w["den_pos19"], w["blocks19"])
    d1 = np.zeros(L, np.uint8); d2 = np.zeros(L, np.uint8); gq = np.full(L, -1, np.float32)
    ok = (p38 >= b0) & (p38 < b0 + L)
    idx = p38[ok] - b0
    d1[idx] = w["den_gt"][ok, 0]; d2[idx] = w["den_gt"][ok, 1]; gq[idx] = w["den_gq_all"][ok]
    return d1, d2, gq

def consensus_full(refseq, pos, ref, alt, freq, b0, L):
    c = refseq.copy()
    idx = pos - b0; ok = (idx >= 0) & (idx < L)
    c[idx[ok]] = np.where(freq[ok] >= 0.5, alt[ok], ref[ok])
    return c

def bucket(t):
    t = t * 1000
    if t < 300: return "<300 ka"
    if t < 500: return "300-500 ka"
    if t <= 1200: return "500 ka-1.2 Ma"
    return ">1.2 Ma"

def step1(nm):
    r = apc[nm]; b, e = int(r["hg38_start"]), int(r["hg38_end"]); L = e - b + 1
    w, H = load(nm); g, core = groups_core(nm, w, H)
    z = dict(np.load(A + "epo/%s.npz" % nm)); assert int(z["b38"]) == b
    anc = anc_consensus(z); Hs = z["H"]
    pos = w["pos"][core]; ref = np.array([CODE.get(str(x), 0) for x in w["ref"][core]]); alt = np.array([CODE.get(str(x), 0) for x in w["alt"][core]])
    Hc = H[core]; pb = Hc[:, g["blk"]].mean(1); po = Hc[:, g["ord"]].mean(1)
    cb = consensus_full(Hs, pos, ref, alt, pb, b, L); co = consensus_full(Hs, pos, ref, alt, po, b, L)
    b0 = int(w["b0"]); d1f, d2f, gqf = den_arrays(w, int(w["e0"]) - b0 + 1, b0)
    off = b - b0; d1 = d1f[off:off + L]; d2 = d2f[off:off + L]; gq = gqf[off:off + L]
    called = (d1 > 0) & (cb > 0) & (co > 0)
    het = called & (d1 != d2)
    dd1 = int((called & (d1 != cb)).sum()); dd2 = int((called & (d2 != cb)).sum())
    dc = d1 if dd1 <= dd2 else d2
    res = dict(n_blk_haps=int(g["blk"].sum()), n_ord_haps=int(g["ord"].sum()), f_blk_found=round(g["f_blk"], 3),
               core_bp=L, den_callable_frac=round(float(((d1 > 0)).mean()), 3), den_het_sites_core=int(het.sum()),
               den_status="heterozygous" if het.sum() > 0 else "homozygous", den_gq_median_core=float(np.median(gq[d1 > 0])) if (d1 > 0).any() else -1)
    diag = ((pb >= 0.65) & (po <= 0.15)) | ((pb <= 0.35) & (po >= 0.85))
    cnt = dict(diag=0, pol=0, new_shared=0, new_shared_noncpg=0, new_shared_tv=0, new_notshared=0,
               anc_shared=0, anc_shared_noncpg=0, anc_notshared=0, new_shared_strict_hom=0, diag_den_het=0)
    for k in np.where(diag)[0]:
        i = int(pos[k] - b)
        if i < 0 or i >= L or anc[i] == 0: continue
        cnt["diag"] += 1
        blk_al = alt[k] if pb[k] >= 0.5 else ref[k]
        if d1[i] == 0: continue
        a = int(anc[i]); cnt["pol"] += 1
        den_has = (d1[i] == blk_al) or (d2[i] == blk_al); den_hom = (d1[i] == blk_al) and (d2[i] == blk_al)
        if d1[i] != d2[i]: cnt["diag_den_het"] += 1
        cpg = is_cpg(Hs, i) or is_cpg(anc, i)
        if blk_al != a:
            if den_has:
                cnt["new_shared"] += 1
                if not cpg: cnt["new_shared_noncpg"] += 1
                if tv(blk_al, a): cnt["new_shared_tv"] += 1
                if den_hom: cnt["new_shared_strict_hom"] += 1
            else: cnt["new_notshared"] += 1
        else:
            if den_has:
                cnt["anc_shared"] += 1
                if not cpg: cnt["anc_shared_noncpg"] += 1
            else: cnt["anc_notshared"] += 1
    res.update({"s1_" + k: v for k, v in cnt.items()})
    tot_sh = cnt["new_shared"] + cnt["anc_shared"]
    res["s1_new_share_frac"] = round(cnt["new_shared"] / tot_sh, 3) if tot_sh else ""
    tot_nc = cnt["new_shared_noncpg"] + cnt["anc_shared_noncpg"]
    res["s1_new_share_frac_noncpg"] = round(cnt["new_shared_noncpg"] / tot_nc, 3) if tot_nc else ""
    cpgmask = np.array([is_cpg(Hs, i) for i in range(L)])
    def dv(mask, x, y, mode="all"):
        m = mask & (x > 0) & (y > 0); n = int(m.sum())
        diff = m & (x != y)
        if mode == "tv":
            diff = np.array([bool(d) and tv(int(p), int(q)) for d, p, q in zip(diff, x, y)])
        if mode == "nodmg":
            diff = np.array([bool(d) and not ctmismatch(int(p), int(q)) for d, p, q in zip(diff, x, y)])
        if mode == "noncpg":
            n = int((m & ~cpgmask).sum()); diff = diff & ~cpgmask
        return (10000.0 * diff.sum() / n if n else float("nan")), n
    hi = called & (gq >= 30)
    for tag, mask in (("all", called), ("gq30", hi)):
        for mode in ("all", "tv", "nodmg", "noncpg"):
            v, n = dv(mask, cb, dc, mode); res["d_blk_den_%s_%s" % (tag, mode)] = round(float(v), 3)
            if mode == "all": res["n_sites_%s" % tag] = n
    v, n = dv(called, cb, co); res["d_blk_ord"] = round(float(v), 3)
    v, n = dv(called, co, dc); res["d_ord_den"] = round(float(v), 3)
    idx = pos - b; inr = (idx >= 0) & (idx < L)
    hb = Hc[:, g["blk"]][inr].astype(float); nb = hb.shape[1]
    ssum = hb.sum(1); res["within_blk_div_per10kb"] = round(float((2 * ssum * (nb - ssum) / (nb * (nb - 1))).sum() * 10000 / max(1, int(called.sum()))), 3)
    ratio = float(r["ape_rate_ratio_gorilla_orang_mean"]) if r["ape_rate_ratio_gorilla_orang_mean"] else 1.0
    res["ape_rate_ratio"] = ratio
    for mode in ("all", "tv", "nodmg", "noncpg"):
        d = res["d_blk_den_all_" + mode]
        res["split_den_uncal_Ma_" + mode] = round(d * 0.10 + FOSSIL_DEN_MA, 3)
        res["split_den_apecal_Ma_" + mode] = round(d * 0.10 / ratio + FOSSIL_DEN_MA, 3)
    C = z["C"]; okc = (Hs > 0) & (C > 0) & (Hs != C)
    ftv = float(np.mean([tv(int(p), int(q)) for p, q in zip(Hs[okc], C[okc])])) if okc.sum() else float("nan")
    res["local_tv_fraction_human_chimp"] = round(ftv, 3)
    for key in ("split_den_uncal_Ma_tv", "split_den_apecal_Ma_tv"):
        d = res[key] - FOSSIL_DEN_MA
        res[key + "_scaled"] = round(d / ftv + FOSSIL_DEN_MA, 3) if ftv == ftv and ftv > 0 else ""
    res["split_blk_ord_apecal_Ma"] = round(res["d_blk_ord"] * 0.10 / ratio, 3)
    res["catalog_t_blk_den_cal_Ma"] = t2[nm]["t_blk_den_cal_Ma"] if nm in t2 else ""
    res["bucket_apecal"] = bucket(res["split_den_apecal_Ma_all"])
    res["bucket_uncal"] = bucket(res["split_den_uncal_Ma_all"])
    res["bucket_damage_excluded"] = bucket(res["split_den_apecal_Ma_nodmg"])
    res["bucket_gq30"] = bucket(res["d_blk_den_gq30_all"] * 0.10 / ratio + FOSSIL_DEN_MA)
    return res

BIN = 5000
MINCALL = 1500
def bin_profiles(nm):
    w, H = load(nm); g, core = groups_core(nm, w, H)
    b, e, b0, e0 = int(w["b38"]), int(w["e38"]), int(w["b0"]), int(w["e0"])
    L = e0 - b0 + 1
    pos = w["pos"]; pb = H[:, g["blk"]].mean(1); po = H[:, g["ord"]].mean(1)
    ref = np.array([CODE.get(str(x), 0) for x in w["ref"]]); alt = np.array([CODE.get(str(x), 0) for x in w["alt"]])
    cb_alt = pb >= 0.5; co_alt = po >= 0.5
    cb = np.where(cb_alt, alt, ref); co = np.where(co_alt, alt, ref)
    d1f, d2f, gqf = den_arrays(w, L, b0)
    ii = pos - b0; inr = (ii >= 0) & (ii < L)
    x1 = np.zeros(len(pos), np.uint8); x2 = np.zeros(len(pos), np.uint8)
    x1[inr] = d1f[ii[inr]]; x2[inr] = d2f[ii[inr]]
    edges = np.arange(b0, e0 + 2, BIN); nb = len(edges) - 1
    prof = []
    binidx = np.searchsorted(edges, pos, "right") - 1
    for k in range(nb):
        s, t = int(edges[k]), int(edges[k + 1])
        ncall = int((d1f[s - b0:t - b0] > 0).sum())
        m = (binidx == k) & (x1 > 0)
        dbo = int((cb[m] != co[m]).sum())
        dbd = min(int((cb[m] != x1[m]).sum()), int((cb[m] != x2[m]).sum()))
        dod = min(int((co[m] != x1[m]).sum()), int((co[m] != x2[m]).sum()))
        good = ncall >= MINCALL
        prof.append(dict(s=s, e=t, mid=(s + t) // 2, ncall=ncall, good=bool(good),
                         afr=(10000.0 * dbo / ncall) if good else float("nan"),
                         den=(10000.0 * (dod - dbd) / ncall) if good else float("nan"),
                         dbo=dbo, dbd=dbd, dod=dod))
    return w, g, prof, (b, e, b0, e0)

def smooth(vals):
    out = []
    for k in range(len(vals)):
        wv = [vals[j] for j in (k - 1, k, k + 1) if 0 <= j < len(vals) and vals[j] == vals[j]]
        out.append(float(np.mean(wv)) if wv else float("nan"))
    return out

def walk(prof, core_bins, side, key, thr):
    vals = smooth([p[key] for p in prof])
    rng = list(range(min(core_bins) - 1, -1, -1)) if side == "L" else list(range(max(core_bins) + 1, len(prof)))
    core_edge = prof[min(core_bins)]["s"] if side == "L" else prof[max(core_bins)]["e"]
    low_run = []
    for k in rng:
        v = vals[k]
        if v != v: continue
        if v < thr:
            low_run.append(k)
            if len(low_run) >= 2:
                kk = low_run[0]
                bp = prof[kk]["e"] if side == "L" else prof[kk]["s"]
                return abs(bp - core_edge), False, bp
        else:
            low_run = []
    end = prof[0]["s"] if side == "L" else prof[-1]["e"]
    return abs(end - core_edge), True, end

def hot(ch, x, halfwin=5000):
    v = bw.values("chr" + str(ch), max(0, x - halfwin), x + halfwin, numpy=True)
    v = v[~np.isnan(v)]
    return (float(v.mean()), float(v.max())) if len(v) else (float("nan"), float("nan"))

def nanmed(x):
    x = [v for v in x if v == v]
    return float(np.median(x)) if x else float("nan")

def step2(nm):
    w, g, prof, (b, e, b0, e0) = bin_profiles(nm); ch = str(w["ch"])
    core_bins = [k for k, p in enumerate(prof) if p["e"] > b and p["s"] < e + 1]
    outer = [p for p in prof if p["e"] <= b0 + 100000 or p["s"] >= e0 - 100000]
    coreP = [prof[k] for k in core_bins]
    out = {}
    thr = {}
    for key in ("afr", "den"):
        cs = nanmed([p[key] for p in coreP]); bg = nanmed([p[key] for p in outer])
        thr[key] = bg + 0.5 * (cs - bg)
        out["s2_%s_core_signal" % key] = round(cs, 2); out["s2_%s_background" % key] = round(bg, 2); out["s2_%s_thr" % key] = round(thr[key], 2)
    res = {}
    for side in "LR":
        res["afr" + side] = walk(prof, core_bins, side, "afr", thr["afr"])
        res["den" + side] = walk(prof, core_bins, side, "den", thr["den"])
    for who in ("afr", "den"):
        for side in "LR":
            ext, cens, bp = res[who + side]
            out["s2_%s_ext_%s_kb" % (who, side)] = round(ext / 1000, 1); out["s2_%s_%s_censored" % (who, side)] = bool(cens)
            out["s2_%s_bp_%s" % (who, side)] = int(bp)
            hm, hx = hot(ch, bp); out["s2_%s_bp_%s_hot_mean" % (who, side)] = round(hm, 2); out["s2_%s_bp_%s_hot_max" % (who, side)] = round(hx, 2)
            out["s2_%s_bp_%s_on_hotspot" % (who, side)] = bool(hx >= 5.0) if hx == hx else ""
    corelen = e - b + 1
    out["s2_afr_tract_kb"] = round((corelen + res["afrL"][0] + res["afrR"][0]) / 1000, 1)
    out["s2_den_tract_kb"] = round((corelen + res["denL"][0] + res["denR"][0]) / 1000, 1)
    out["s2_afr_any_censored"] = bool(res["afrL"][1] or res["afrR"][1]); out["s2_den_any_censored"] = bool(res["denL"][1] or res["denR"][1])
    dl = abs(res["afrL"][2] - res["denL"][2]); dr = abs(res["afrR"][2] - res["denR"][2])
    out["s2_bp_diff_L_kb"] = round(dl / 1000, 1); out["s2_bp_diff_R_kb"] = round(dr / 1000, 1)
    same = int(dl <= 15000) + int(dr <= 15000)
    out["s2_breakpoints"] = {2: "both ends similar", 1: "one end similar", 0: "both ends different"}[same]
    shared_hot = []
    for side, dd in (("L", dl), ("R", dr)):
        if dd <= 15000:
            shared_hot.append(bool(out["s2_afr_bp_%s_on_hotspot" % side] is True or out["s2_den_bp_%s_on_hotspot" % side] is True))
    out["s2_shared_end_on_hotspot"] = (any(shared_hot) if shared_hot else "")
    v = bw.values("chr" + ch, b, e, numpy=True); out["s2_core_decode_cMMb"] = round(float(np.nanmean(v)), 3)
    out["_prof"] = prof
    return out

if __name__ == "__main__":
    ids = list(apc)
    if len(sys.argv) > 1: ids = [i for i in ids if any(a in i for a in sys.argv[1:])]
    rows = []; profs = {}
    for nm in ids:
        if not os.path.exists(O + "windows/%s.npz" % nm): print("missing", nm); continue
        r1 = step1(nm); r2 = step2(nm); profs[nm] = r2.pop("_prof")
        row = dict(id=nm, ch=int(apc[nm]["ch"]), hg19_start=int(apc[nm]["hg19_start"]), hg38_start=int(apc[nm]["hg38_start"]), hg38_end=int(apc[nm]["hg38_end"]))
        row.update(r1); row.update(r2); rows.append(row)
        print(nm[16:], "blk", row["n_blk_haps"], "new", row["s1_new_shared"], "anc", row["s1_anc_shared"], "| dBD", row["d_blk_den_all_all"], "dBO", row["d_blk_ord"], "split", row["split_den_apecal_Ma_all"], row["bucket_apecal"], "cat", row["catalog_t_blk_den_cal_Ma"],
              "| tract afr", row["s2_afr_tract_kb"], "den", row["s2_den_tract_kb"], row["s2_breakpoints"], "denmatch", row["s2_den_core_signal"], flush=True)
    json.dump(dict(rows=rows, profs=profs), open(O + "scratch/analysis%s.json" % ("_partial" if len(sys.argv) > 1 else ""), "w"), default=str)
