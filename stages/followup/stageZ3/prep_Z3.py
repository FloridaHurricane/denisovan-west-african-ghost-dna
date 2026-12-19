# Stage Z3 prep: groups, YRI TRACE tracts on chr1-17 (hg38 native), classes S/P/O, fetch plan with byte estimates.
import sys, os, gzip, json, random, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageZ3"); from z3lib import *
CHROMS = CHROMS + ["21", "22"]; MAIN = [str(i) for i in range(1, 18)]
def get(url, fn, tag):
    if not os.path.exists(fn): open(fn, "wb").write(L.http(url, tag=tag))
    return fn
if not os.path.exists(L.LOG): open(L.LOG, "w").write("5193270\tpip_cyvcf2_wheel\tstream\n")
get("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz", SC + "hg38ToHg19.over.chain.gz", "chain_hg38ToHg19")
meta = get("https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/metadata/hgdp_wgs.20190516.metadata.txt", SC + "hgdp_meta.txt", "hgdp_meta")
get("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel", SC + "panel.txt", "panel")
if not os.path.exists(SC + "groups.json"):
    h, rid = header("21"); txt = h[9:].split(b"\x00")[0].decode(); vs = [l for l in txt.split("\n") if l.startswith("#CHROM")][0].split("\t")[9:]; S = set(vs); pop = {}
    for l in list(open(meta))[1:]:
        t = l.rstrip("\n").split("\t"); ids = [t[0]] + ([t[1].split(".", 1)[1]] if "." in t[1] else [])
        for i in ids:
            if i in S: pop[i] = t[5]
    pan = [l.rstrip("\n").split("\t") for l in open(SC + "panel.txt")][1:]
    g = {k: sorted(s for s, p in pop.items() if p == k) for k in ("San", "Mbuti")}
    g["YRI"] = [p[0] for p in pan if p[1] == "YRI" and p[0] in S]; g["EUR"] = [p[0] for p in pan if p[2] == "EUR" and p[0] in S]; g["EAS"] = [p[0] for p in pan if p[2] == "EAS" and p[0] in S]
    json.dump(g, open(SC + "groups.json", "w")); print({k: len(v) for k, v in g.items()}, flush=True)
sizes = {l.split()[0]: int(l.split()[1]) for l in open("/workspace/ghost-dna/overlap/meta/trace_zenodo__data__metadata__hg38.chrom.sizes")}
def bed(fn):
    d = {}
    for l in gzip.open("/workspace/ghost-dna/overlap/results/" + fn, "rt"):
        c, s, e = l.split()[:3]
        if c[3:] in CHROMS: d.setdefault(c, []).append((int(s), int(e)))
    return {c: np.array(sorted(v)) for c, v in d.items()}
BS = bed("bed_shared_all6_any1hap.bed.gz"); BP = bed("bed_yri_only_absent_outside_YRI_any1hap.bed.gz")
def frac(b, s, e):
    if b is None: return 0.0
    i = np.searchsorted(b[:, 1], s, side="right"); tot = 0
    while i < len(b) and b[i, 0] < e: tot += max(0, min(e, b[i, 1]) - max(s, b[i, 0])); i += 1
    return tot / (e - s)
t = pd.read_csv("/workspace/ghost-dna/overlap/trace_filtered/trace_t15000_wafr.tsv.gz", sep="\t")
t = t[t.chromosome.isin(["chr" + c for c in CHROMS])].copy(); print("YRI TRACE rows chr1-17", len(t), t.assign_label.value_counts().to_dict())
rows = []
for r in t.itertuples(index=False):
    fs = frac(BS.get(r.chromosome), r.start, r.end); fp = frac(BP.get(r.chromosome), r.start, r.end)
    cls = "S" if fs >= 0.5 else ("P" if fp >= 0.5 else "O")
    rows.append((r.chromosome[3:], r.start, r.end, r.assign_label, float(r.mean_posterior), r.samplename, cls, fs, fp))
T = pd.DataFrame(rows, columns=["ch", "s", "e", "label", "post", "hap", "cls", "fS", "fP"]); T["len"] = T.e - T.s
T.to_csv(SC + "tracts_chr1_17_hg38.tsv", sep="\t", index=False)
G = T[T.label == "Ghost"]; print("Ghost", len(G), G.cls.value_counts().to_dict(), "Mb by class", (G.groupby("cls").len.sum() / 1e6).round(1).to_dict())
FL = 100000
def merge(iv, gap=50000):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + gap: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
plan_S = {ch: merge([(int(a) - FL, int(b) + FL) for a, b in zip(g.s, g.e)]) for ch, g in G[G.cls == "S"].groupby("ch")}
IDX = {ch: csi(ch) for ch in CHROMS}; HD = {ch: header(ch) for ch in CHROMS}
def est(ch, a, b): return est_bytes(IDX[ch], HD[ch][1], max(a, 1), b)
estS = {ch: sum(est(ch, a, b) for a, b in v) for ch, v in plan_S.items()}
print("S loci", {ch: len(v) for ch, v in plan_S.items()}, "total S loci", sum(len(v) for v in plan_S.values()), "Mb", sum(b - a for v in plan_S.values() for a, b in v) / 1e6, "est MB", sum(estS.values()) / 1e6)
json.dump(dict(plan_S=plan_S, estS=estS), open(SC + "planS_all.json", "w"))

# split long merged regions into <=3 Mb pieces overlapping 400 kb; keep list of (ch, a, b, kind)
def split(ch, a, b, kind, maxlen=3000000, ov=400000):
    a = max(a, 1)
    if b - a <= maxlen: return [(ch, a, b, kind)]
    out = []; x = a
    while True:
        y = min(b, x + 2500000); out.append((ch, x, y, kind))
        if y >= b: break
        x = y - ov
    return out
jobs = [j for ch, v in plan_S.items() for a, b in v for j in split(ch, a, b, "S")]
estS_tot = sum(est(ch, a, b) for ch, a, b, k in jobs)
print("S jobs", len(jobs), "est MB", estS_tot / 1e6, "of which bridge chr21-22 MB", sum(est(ch, a, b) for ch, a, b, k in jobs if ch in ("21", "22")) / 1e6)
rng = random.Random(20261217); BUDGET = float(os.environ.get("Z3_RBUDGET", 1.0e9))
cen = {}
for l in open("/workspace/ghost-dna/overlap/meta/trace_zenodo__data__metadata__centromeres_grch38.singer_exclude_regions.bed"):
    f = l.split()
    if len(f) >= 3: cen.setdefault(f[0], []).append((int(f[1]), int(f[2])))
cand = {ch: [] for ch in MAIN}
for ch in MAIN:
    tr = T[T.ch == ch]; pl = [(a, b) for a, b in plan_S.get(ch, [])]
    for b0 in range(8000000, sizes["chr" + ch] - 4000000, 1000000):
        if ((tr.s < b0 + 1000000) & (tr.e > b0)).sum() < 5: continue
        if any(a < b0 + 1000000 + FL and b > b0 - FL for a, b in pl): continue
        if any(a < b0 + 1000000 + FL and b > b0 - FL for a, b in cen.get("chr" + ch, [])): continue
        cand[ch].append(b0)
    rng.shuffle(cand[ch])
tot_len = sum(sizes["chr" + ch] for ch in MAIN); chosen = []; spent = 0; ptr = {ch: 0 for ch in MAIN}
# round-robin weighted by chromosome length until budget used
quota = {ch: sizes["chr" + ch] / tot_len for ch in MAIN}; credit = {ch: 0.0 for ch in MAIN}
while spent < BUDGET * 0.985:
    progressed = False
    for ch in MAIN:
        credit[ch] += quota[ch]
        if credit[ch] >= 1 / 1.0 * quota[ch] * 0 + max(quota.values()) and ptr[ch] < len(cand[ch]):
            credit[ch] -= max(quota.values()); b0 = cand[ch][ptr[ch]]; ptr[ch] += 1
            e = est(ch, b0 - FL, b0 + 1000000 + FL)
            if spent + e > BUDGET: continue
            spent += e; chosen.append((ch, b0 - FL, b0 + 1000000 + FL, "R")); progressed = True
    if not progressed and all(ptr[ch] >= len(cand[ch]) for ch in MAIN): break
    if not progressed and spent == 0: break
    if len(chosen) > 2000: break
from collections import Counter
print("random blocks", len(chosen), "est MB", spent / 1e6, "per chr", dict(sorted(Counter(c[0] for c in chosen).items(), key=lambda x: int(x[0]))))
alljobs = sorted(jobs + chosen, key=lambda j: (int(j[0]), j[1]))
json.dump(dict(jobs=alljobs, estS=estS_tot, estR=spent), open(SC + "plan.json", "w"))
print("TOTAL est MB %.0f; bytes used so far MB %.2f" % ((estS_tot + spent) / 1e6, L.used() / 1e6))
