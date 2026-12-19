# Stage W (UNTESTED-HYPOTHESIS WORK): overlap of BetaScan top-1% balancing-selection calls (Siewert & Voight 2017, Zenodo 10.5281/zenodo.7842399, CC-BY-4.0)
# with Africa-private deep windows, the chr10 haplotype-D locus, and TRACE all-human shared tracts; effect on Stage E gap and Stage U depth gradient.
import json, glob, os, re, bisect, collections
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
F = "/workspace/ghost-dna/followup/"; W = F + "stageW/"; BD = W + "scratch/SiewertEA_BetaScores/"
rng = np.random.default_rng(20261217)
AFR5 = ["YRI", "LWK", "ESN", "MSL", "GWD"]; EUR5 = ["CEU", "GBR", "FIN", "TSI", "IBS"]
# ---------------- load BetaScan top-1%
core = {}; span = {}; score = {}; npop = {}; allrows = {}
ALLPOPS = sorted(re.search(r"IncX(\w+)\.txt", f).group(1) for f in glob.glob(BD + "TopScoring*.txt"))
for pop in ALLPOPS:
    rows = []
    with open(BD + "TopScoringHapsAllChromInc X%s.txt".replace(" ", "") % pop) as f:
        for l in f:
            p = l.rstrip(chr(10)).split(chr(9))
            if len(p) < 7 or not p[1].strip().isdigit(): continue
            snps = [int(x) for x in re.findall(r"\d+", p[4])]
            rows.append((p[0], int(p[1]), float(p[2]), float(p[3]), min(snps), max(snps), p[5], int(p[6])))
    allrows[pop] = rows
def merge(iv):
    iv.sort(); out = []
    for a, b in iv:
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
def build(pops):
    c = collections.defaultdict(list); s = collections.defaultdict(list)
    for pop in pops:
        for ch, pos, sc, ff, lo, hi, g, n in allrows[pop]: c[ch].append(pos); s[ch].append((lo, hi))
    C = {ch: np.array(sorted(set(v))) for ch, v in c.items()}
    S = {}
    for ch, v in s.items():
        m = merge([list(x) for x in v]); S[ch] = (np.array([a for a, b in m]), np.array([b for a, b in m]))
    return C, S
SETS = {"YRI": ["YRI"], "AFR5": AFR5, "EUR5": EUR5}
BC = {k: build(v) for k, v in SETS.items()}
def hit_core(k, ch, a, b):
    c = BC[k][0].get(ch); 
    if c is None: return 0
    return int(np.searchsorted(c, b, "left") - np.searchsorted(c, a, "left"))
def hit_span(k, ch, a, b):
    s = BC[k][1].get(ch)
    if s is None: return 0
    lo, hi = s; i = np.searchsorted(lo, b, "left")
    return int(i > 0 and hi[i - 1] >= a)
DEFS = {"span": hit_span, "core": hit_core}
# ---------------- callability (D&S 2020 50-kb windows; mask_YRI = fraction passing the 1000G strict mask)
ds = pd.read_csv("/workspace/ghost-dna/subtract/ds_windows_hg19_hg38.tsv.gz", sep="\t", usecols=["c", "s", "e", "mask_YRI"]); ds = ds.dropna(subset=["mask_YRI"])
DS = {}; 
for c, g in ds.groupby("c"):
    g = g.sort_values("s"); DS[c[3:]] = (g.s.values, g.e.values, g.mask_YRI.values)
def mask_at(ch, pos):
    d = DS.get(ch)
    if d is None: return np.nan
    i = np.searchsorted(d[0], pos, "right") - 1
    return float(d[2][i]) if i >= 0 and d[0][i] <= pos < d[1][i] else np.nan
CH = [c for c in DS]; pool_all = [(c, int(s), int(e), float(m)) for c in CH for s, e, m in zip(*DS[c]) if m >= 0.5]
pool_mask = np.array([p[3] for p in pool_all])
# ---------------- target sets
SJ = json.load(open(F + "stageS/results/stageS_den_background.json"))
yri = SJ["rows_yri"]; san = SJ["rows_san"]
T = {"YRI_private_all": [(r["ch"], r["s0"], r["driver"], r["dxy"]) for r in yri],
     "YRI_drivers": [(r["ch"], r["s0"], r["driver"], r["dxy"]) for r in yri if r["driver"]],
     "YRI_nondriver_private": [(r["ch"], r["s0"], r["driver"], r["dxy"]) for r in yri if not r["driver"]],
     "SanMbuti_private_all": [(r["ch"], r["s0"], r["driver"], r["dxy"]) for r in san],
     "SanMbuti_drivers": [(r["ch"], r["s0"], r["driver"], r["dxy"]) for r in san if r["driver"]],
     "SanMbuti_nondriver_private": [(r["ch"], r["s0"], r["driver"], r["dxy"]) for r in san if not r["driver"]]}
excl = collections.defaultdict(list)
for r in yri + san: excl[r["ch"]].append((r["s0"], r["s0"] + 10000))
for ch in excl: excl[ch].sort()
def overlaps_excl(ch, a, b, extra=None):
    for s, e in excl.get(ch, []):
        if s < b and e > a: return True
    return False
def nearby_pool(ch, s0, L, mask, n=2000):
    out = []
    for k in range(-50, 51):
        if abs(k) < 2: continue
        a = s0 + k * L; b = a + L
        if a < 0: continue
        m = mask_at(ch, a + L // 2)
        if np.isnan(m) or m < 0.5 or (not np.isnan(mask) and abs(m - mask) > 0.1): continue
        if overlaps_excl(ch, a, b): continue
        out.append((ch, a, b))
    return out
def genome_pool(mask, L, n=300):
    cand = np.where(np.abs(pool_mask - mask) <= 0.1)[0] if not np.isnan(mask) else np.where(pool_mask >= 0.5)[0]
    if len(cand) == 0: cand = np.argsort(np.abs(pool_mask - mask))[:3000]
    out = []
    while len(out) < n:
        c, s, e, m = pool_all[rng.choice(cand)]; a = s + int(rng.integers(0, max(1, 50000 - L))); b = a + L
        if not overlaps_excl(c, a, b): out.append((c, a, b))
    return out
def hits(k, d, wins): return np.array([DEFS[d](k, c, a, b) > 0 for c, a, b in wins], bool)
def enrich(tag_targets, L, keys, B=20000):
    """targets: list of (ch, s0). Returns dict per (set, def): obs, expected nearby/genome, p."""
    pools = []
    for ch, s0 in tag_targets:
        m = mask_at(ch, s0 + L // 2); pools.append((m, nearby_pool(ch, s0, L, m), genome_pool(m, L)))
    res = {}
    for k in keys:
        for d in ("span", "core"):
            obs = np.array([DEFS[d](k, ch, s0, s0 + L) > 0 for ch, s0 in tag_targets], bool)
            r = dict(n=len(obs), obs=int(obs.sum()))
            for nm, ix in (("nearby", 1), ("genome", 2)):
                ph = []
                for p in pools:
                    w = p[ix]; ph.append(hits(k, d, w).mean() if w else np.nan)
                ph = np.array(ph); ok = ~np.isnan(ph)
                if ok.sum() == 0: r[nm] = None; continue
                # one random matched control per target, B draws
                sims = np.zeros(B)
                for i, p in enumerate(pools):
                    if not ok[i]: continue
                    sims += (rng.random(B) < ph[i])
                e = float(ph[ok].sum()); o = int(obs[ok].sum())
                r[nm] = dict(expected=round(e, 2), fold=round(o / e, 2) if e > 0 else None, p_enrich=float((1 + (sims >= o).sum()) / (B + 1)), p_deplete=float((1 + (sims <= o).sum()) / (B + 1)), n_used=int(ok.sum()))
            res["%s|%s" % (k, d)] = r
    return res
L10 = 10000; out = dict(source="Siewert & Voight 2017 MBE 34:2996, Zenodo 10.5281/zenodo.7842399, SiewertEA_BetaScores_revised.tar.gz (15,055,861 bytes), CC-BY-4.0; hg19; top 1% unfolded Beta scores per 1000G population, 1-kb windows, p=20")
out["n_top1pct_snps"] = {p: len(allrows[p]) for p in allrows}
out["merged_span_Mb"] = {k: round(sum((hi - lo).sum() for lo, hi in BC[k][1].values()) / 1e6, 1) for k in BC}
print("top1 SNPs", out["n_top1pct_snps"], "merged hap span Mb", out["merged_span_Mb"])
# genome-wide hit rate (callable pool) for reference
samp = genome_pool(np.nan, L10, 4000)
out["genome_window_hit_rate_10kb"] = {"%s|%s" % (k, d): float(hits(k, d, samp).mean()) for k in BC for d in DEFS}
print("genome 10-kb hit rates", out["genome_window_hit_rate_10kb"])
out["windows"] = {}
for nm, t in T.items():
    tt = [(c, s0) for c, s0, dr, dx in t]
    out["windows"][nm] = enrich(tt, L10, ["YRI", "AFR5", "EUR5"]); r = out["windows"][nm]["YRI|span"]
    print(nm, "n", len(tt), "YRI span", r["obs"], r["nearby"]["expected"], r["nearby"]["p_enrich"], r["genome"]["expected"], r["genome"]["p_enrich"], "| AFR5 span", out["windows"][nm]["AFR5|span"]["obs"], out["windows"][nm]["AFR5|span"]["nearby"]["expected"], out["windows"][nm]["AFR5|span"]["nearby"]["p_enrich"], "| EUR5 span", out["windows"][nm]["EUR5|span"]["obs"], out["windows"][nm]["EUR5|span"]["nearby"]["expected"])
# ---- depth confound: hit rate by d_XY tercile among the 150 YRI windows; drivers vs non-drivers, stratified permutation
t = T["YRI_private_all"]; dx = np.array([x[3] for x in t]); dr = np.array([x[2] for x in t]); h = {}
for k in ("YRI", "AFR5"):
    h[k] = np.array([hit_span(k, c, s0, s0 + L10) > 0 for c, s0, _, _ in t])
q = np.quantile(dx, [1 / 3, 2 / 3]); terc = np.digitize(dx, q)
conf = {}
for k in h:
    byt = [[int(h[k][terc == i].sum()), int((terc == i).sum())] for i in range(3)]
    fe = fisher_exact([[h[k][dr].sum(), dr.sum() - h[k][dr].sum()], [h[k][~dr].sum(), (~dr).sum() - h[k][~dr].sum()]])
    obs = h[k][dr].sum(); cnt = 0; B = 20000
    for _ in range(B):
        perm = dr.copy()
        for i in range(3):
            ix = np.where(terc == i)[0]; perm[ix] = rng.permutation(dr[ix])
        cnt += h[k][perm].sum() >= obs
    conf[k] = dict(hit_by_dxy_tercile_low_mid_high=byt, driver_hits=[int(obs), int(dr.sum())], nondriver_hits=[int(h[k][~dr].sum()), int((~dr).sum())], fisher_p=float(fe[1]), strat_perm_p_driver_ge=float((1 + cnt) / (B + 1)))
out["depth_confound_YRI150"] = conf; print("confound", json.dumps(conf))
# ---------------- chr10 locus + other DEN driver loci: top-1% calls nearby (all 26 pops pulled from 10 pops files)
def near(ch, a, b):
    L = []
    for pop in allrows:
        for r in allrows[pop]:
            if r[0] == ch and r[4] <= b and r[5] >= a: L.append((pop, r[1], r[2], r[3], r[4], r[5], r[6], r[7]))
    return L
loci = {"chr10_D_tract_66.424-66.459": ("10", 66424408, 66458668), "chr10_66.35-66.65_context": ("10", 66350000, 66650000), "chr10_122.42": ("10", 122410000, 122430000), "chr1_153.47": ("1", 153460000, 153480000)}
out["loci"] = {}
for nm, (ch, a, b) in loci.items():
    Lh = near(ch, a, b); byp = collections.defaultdict(list)
    for x in Lh: byp[x[0]].append(x)
    out["loci"][nm] = dict(window=[ch, a, b], n_calls=len(Lh), pops=sorted(byp), best=sorted([dict(pop=x[0], core=x[1], beta=round(x[2], 1), folded_freq=x[3], hap_span=[x[4], x[5]], gene=x[6], n_pops=x[7]) for x in Lh], key=lambda d: -d["beta"])[:5],
                           YRI_hit=bool(byp.get("YRI")), AFR5_hit=any(p in byp for p in AFR5), EUR5_hit=any(p in byp for p in EUR5))
    print(nm, "calls", len(Lh), "pops", sorted(byp), [ (x["pop"], x["core"], x["beta"], x["n_pops"], x["gene"]) for x in out["loci"][nm]["best"][:3]])
# nearest YRI top-1% hap span to each driver locus (distance, kb)
def nearest(ch, a, b, k="YRI"):
    lo, hi = BC[k][1].get(ch, ([], [])); best = None
    for l_, h_ in zip(lo, hi):
        d = 0 if (l_ <= b and h_ >= a) else min(abs(l_ - b), abs(h_ - a))
        if best is None or d < best[0]: best = (int(d), int(l_), int(h_))
    return best
out["nearest_YRI_span_to_loci_bp"] = {nm: nearest(c, a, b) for nm, (c, a, b) in loci.items() if "context" not in nm}; print("nearest YRI span", out["nearest_YRI_span_to_loci_bp"])
# ---------------- TRACE shared tracts
SU = json.load(open(F + "stageB/sets_BC_hg19.json")); units = [(c[3:], int(a), int(b)) for c, a, b in SU["S"]]; flank = [(c[3:], int(a), int(b)) for c, a, b in SU["F"]]
sh_excl = collections.defaultdict(list)
for c, a, b in units: sh_excl[c].append((a, b))
def ctrl_hits(k, d, ch, a, b, kind, n=200):
    Lq = b - a; m = mask_at(ch, (a + b) // 2); res = []
    if kind == "nearby":
        tries = 0
        while len(res) < n and tries < 4000:
            tries += 1; off = int(rng.integers(20000, 500000)) * (1 if rng.random() < 0.5 else -1); a2 = max(0, a + off); b2 = a2 + Lq; m2 = mask_at(ch, (a2 + b2) // 2)
            if np.isnan(m2) or m2 < 0.5 or (not np.isnan(m) and abs(m2 - m) > 0.1): continue
            if any(s < b2 and e > a2 for s, e in sh_excl[ch]): continue
            res.append(DEFS[d](k, ch, a2, b2) > 0)
    else:
        cand = np.where(np.abs(pool_mask - m) <= 0.1)[0] if not np.isnan(m) else np.where(pool_mask >= 0.5)[0]
        if len(cand) == 0: cand = np.argsort(np.abs(pool_mask - m))[:3000]
        while len(res) < n:
            c, s, e, mm = pool_all[rng.choice(cand)]; a2 = s + int(rng.integers(0, 50000)); b2 = a2 + Lq
            if any(s_ < b2 and e_ > a2 for s_, e_ in sh_excl.get(c, [])): continue
            res.append(DEFS[d](k, c, a2, b2) > 0)
    return float(np.mean(res)) if res else np.nan
out["shared_units"] = {"n": len(units), "Mb": round(sum(b - a for _, a, b in units) / 1e6, 2)}; hit_unit = {}
for k in ("YRI", "AFR5", "EUR5"):
    for d in ("span", "core"):
        obs = np.array([DEFS[d](k, c, a, b) > 0 for c, a, b in units], bool); hit_unit[(k, d)] = obs
        r = dict(obs=int(obs.sum()), n=len(units))
        fl = np.array([DEFS[d](k, c, a, b) > 0 for c, a, b in flank], bool); r["flank_sets_hit_frac"] = float(fl.mean())
        for kind in ("nearby", "genome"):
            ph = np.array([ctrl_hits(k, d, c, a, b, kind, 120) for c, a, b in units]); ok = ~np.isnan(ph)
            B = 10000; sims = np.zeros(B)
            for i in np.where(ok)[0]: sims += (rng.random(B) < ph[i])
            o = int(obs[ok].sum()); e = float(ph[ok].sum()); r[kind] = dict(expected=round(e, 1), fold=round(o / e, 2) if e else None, p_enrich=float((1 + (sims >= o).sum()) / (B + 1)), p_deplete=float((1 + (sims <= o).sum()) / (B + 1)))
        out["shared_units"]["%s|%s" % (k, d)] = r
        print("shared", k, d, r["obs"], "/", r["n"], r["nearby"], r["genome"], "flank frac", round(r["flank_sets_hit_frac"], 3))
# ---------------- Stage E gap with/without BetaScan-hit units
z = np.load(F + "stageE/results/unit_spectra.npz"); US, UC = z["US"], z["UC_M1"]
ue = pd.read_csv(F + "stageE/results/S_units_confidence.tsv", sep="\t"); ue.columns = ["ch", "s", "e", "nbin", "post_mean", "post_minpop", "len_mean", "n_all", "n_minpop", "n_YRI", "n_LWK", "post_YRI", "bp"]
key = {(c, a, b): i for i, (c, a, b) in enumerate(units)}; ue["ch"] = ue.ch.str[3:]
assert all((r.ch, r.s, r.e) in key for r in ue.itertuples()), "units mismatch"
def exc(c): return c[81:100].mean() / c[20:81].mean()
def gap(ix): return exc(US[ix].sum(0)) - exc(UC[ix].sum(0)), exc(US[ix].sum(0)), exc(UC[ix].sum(0))
def gap_ci(ix, B=1500):
    g = [gap(rng.choice(ix, len(ix)))[0] for _ in range(B)]; return np.percentile(g, [2.5, 97.5]).tolist()
ge = {}
for k, d in (("YRI", "span"), ("AFR5", "span"), ("YRI", "core"), ("AFR5", "core")):
    hv = np.array([hit_unit[(k, d)][key[(r.ch, r.s, r.e)]] for r in ue.itertuples()]); res = {}
    for lab, ix in (("all", np.arange(len(ue))), ("excluding_hits", np.where(~hv)[0]), ("hit_units_only", np.where(hv)[0])):
        if len(ix) < 5: res[lab] = dict(n=len(ix)); continue
        g, s_, c_ = gap(ix); res[lab] = dict(n_units=int(len(ix)), Mb=round(ue.bp.values[ix].sum() / 1e6, 2), S_excess=round(s_, 3), ctrl_excess=round(c_, 3), gap=round(g, 3), ci=[round(x, 3) for x in gap_ci(ix)])
    # high-confidence stratum (Stage E: post_minpop >= 0.95 gap -0.513)
    hc = (ue.post_minpop.values >= 0.95)
    for lab, ix in (("minpop>=0.95_all", np.where(hc)[0]), ("minpop>=0.95_excluding_hits", np.where(hc & ~hv)[0])):
        if len(ix) >= 5: g, s_, c_ = gap(ix); res[lab] = dict(n_units=int(len(ix)), gap=round(g, 3), ci=[round(x, 3) for x in gap_ci(ix)])
    ge["%s|%s" % (k, d)] = res; print("gap", k, d, json.dumps(res))
out["stageE_gap"] = ge
# ---------------- Stage U depth gradient (S tracts, chr18-22) excluding hit units
M = pd.read_csv(F + "stageU/results/real_meta.tsv", sep="\t", dtype={"ch": str}); R = np.load(F + "stageU/results/real_records.npz")["R"]
S_ = (M.cls == "S").values; Ms = M[S_].reset_index(drop=True); Rs = R[S_]
assert (R[S_][:, 0] == 0).all()
tr_hit = {}
for k in ("YRI", "AFR5"):
    tr_hit[k] = np.array([hit_span(k, r.ch, int(r.s), int(r.e)) > 0 for r in Ms.itertuples()])
def Rm(x): return x[:, 2].sum() / ((x[:, 3] + x[:, 4]) / 2).sum()
def Rci(x, g, B=500):
    ug = np.unique(g); idx = {u: np.where(g == u)[0] for u in ug}; v = []
    for _ in range(B):
        ii = np.concatenate([idx[u] for u in rng.choice(ug, len(ug))]); v.append(Rm(x[ii]))
    return np.percentile(v, [2.5, 97.5]).tolist()
post = Rs[:, 36]; bins = {"<=0.97": post < 0.975, "0.98": (post >= 0.975) & (post < 0.985), ">=0.99": post >= 0.985}
ug_ = {}
for k in ("YRI", "AFR5"):
    res = dict(n_tracts_hit=int(tr_hit[k].sum()), n=int(len(Rs)))
    for sub, m in (("all", np.ones(len(Rs), bool)), ("excluding_hits", ~tr_hit[k])):
        res[sub] = {"R_all": [round(Rm(Rs[m]), 3), int(m.sum()), [round(x, 3) for x in Rci(Rs[m], Ms.block.values[m])]]}
        for lab, b in bins.items():
            mm = m & b; res[sub][lab] = [round(Rm(Rs[mm]), 3), int(mm.sum()), [round(x, 3) for x in Rci(Rs[mm], Ms.block.values[mm])]] if mm.sum() >= 5 else [None, int(mm.sum())]
    ug_[k] = res; print("U gradient", k, json.dumps(res))
out["stageU_gradient"] = ug_
json.dump(out, open(W + "results/stageW_betascan.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print("saved")

# ---------------- extras: wide (+-50 kb) windows around drivers/private windows; which windows hit; nearest call in any of 26 pops; gap difference hit vs no-hit
out["wide_pm50kb"] = {}
for nm in ("YRI_drivers", "YRI_private_all", "SanMbuti_drivers", "SanMbuti_private_all"):
    tt = [(c, s0 - 50000) for c, s0, dr_, dx_ in T[nm]]
    rr = enrich(tt, 110000, ["YRI", "AFR5"]); out["wide_pm50kb"][nm] = {k: rr[k] for k in ("YRI|span", "AFR5|span")}
    print("wide", nm, {k: (v["obs"], v["nearby"]["expected"], round(v["nearby"]["p_enrich"], 3), v["genome"]["expected"], round(v["genome"]["p_enrich"], 3)) for k, v in out["wide_pm50kb"][nm].items()})
out["hit_windows"] = {}
for nm in ("YRI_private_all", "SanMbuti_private_all"):
    out["hit_windows"][nm] = [dict(ch=c, s0=s0, driver=bool(dr_), sets=[k for k in ("YRI", "AFR5", "EUR5") if hit_span(k, c, s0, s0 + L10) > 0]) for c, s0, dr_, dx_ in T[nm] if any(hit_span(k, c, s0, s0 + L10) > 0 for k in ("YRI", "AFR5", "EUR5"))]
print("hit windows", json.dumps(out["hit_windows"]))
nearest_any = {}
allspan = collections.defaultdict(list)
for pop in allrows:
    for r in allrows[pop]: allspan[r[0]].append((r[4], r[5], pop))
for nm, (c, a, b) in loci.items():
    if "context" in nm: continue
    best = None
    for lo_, hi_, pop in allspan[c]:
        d = 0 if (lo_ <= b and hi_ >= a) else min(abs(lo_ - b), abs(hi_ - a))
        if best is None or d < best[0]: best = (int(d), pop, int(lo_), int(hi_))
    nearest_any[nm] = best
out["nearest_any_of_26_pops_bp"] = nearest_any; print("nearest any of 26 pops", nearest_any)
dd = {}
for k in ("YRI", "AFR5"):
    hv = np.array([hit_unit[(k, "span")][key[(r.ch, r.s, r.e)]] for r in ue.itertuples()]); a_, b_ = np.where(hv)[0], np.where(~hv)[0]
    v = [gap(rng.choice(a_, len(a_)))[0] - gap(rng.choice(b_, len(b_)))[0] for _ in range(2000)]
    dd[k] = dict(diff=round(gap(a_)[0] - gap(b_)[0], 3), ci=[round(x, 3) for x in np.percentile(v, [2.5, 97.5])], p_two_sided=float(min(1, 2 * min((np.array(v) <= 0).mean(), (np.array(v) >= 0).mean()))))
out["stageE_gap_hit_minus_nohit"] = dd; print("gap diff", dd)
json.dump(out, open(W + "results/stageW_betascan.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print("saved2")
