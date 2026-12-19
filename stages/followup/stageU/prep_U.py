# Stage U prep: lift chr18-22 TRACE YRI tracts hg38->hg19, class them (S shared / P YRI-private / O other), choose fetch intervals, estimate bytes.
import sys, os, gzip, json, random, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); from ulib import *
os.makedirs(SC + "idx", exist_ok=True)
chain = SC + "hg38ToHg19.over.chain.gz"
if not os.path.exists(chain):
    open(chain, "wb").write(L.http("https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz", tag="chain_hg38ToHg19"))
CH = load_chain(chain, ["chr" + c for c in CHROMS])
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
t = t[t.chromosome.isin(["chr" + c for c in CHROMS])].copy(); print("YRI TRACE rows chr18-22", len(t), t.assign_label.value_counts().to_dict())
rows = []
for r in t.itertuples(index=False):
    a = lift(CH[r.chromosome], r.start); b = lift(CH[r.chromosome], r.end - 1)
    if a is None or b is None or not (0.9 < (b - a) / (r.end - r.start) < 1.1): continue
    fs = frac(BS.get(r.chromosome), r.start, r.end); fp = frac(BP.get(r.chromosome), r.start, r.end)
    cls = "S" if fs >= 0.5 else ("P" if fp >= 0.5 else "O")
    rows.append((r.chromosome[3:], a, b + 1, r.assign_label, float(r.mean_posterior), r.samplename, cls, fs, fp))
T = pd.DataFrame(rows, columns=["ch", "s", "e", "label", "post", "hap", "cls", "fS", "fP"]); T["len"] = T.e - T.s
T.to_csv(SC + "tracts_chr18_22_hg19.tsv", sep="\t", index=False)
G = T[T.label == "Ghost"]; print("lifted", len(T), "Ghost", len(G), G.cls.value_counts().to_dict(), "Mb by class", (G.groupby("cls").len.sum() / 1e6).round(1).to_dict())
# fetch plan: (1) all S-class Ghost tracts +-100 kb; (2) random 1-Mb blocks
FL = 100000; S_iv = {}
for ch, g in G[G.cls == "S"].groupby("ch"): S_iv[ch] = sorted((int(a) - FL, int(b) + FL) for a, b in zip(g.s, g.e))
def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1] + 50000: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out
plan = {ch: merge(v) for ch, v in S_iv.items()}
refs = {}
for ch in CHROMS:
    tb = SC + "idx/kg%s.tbi" % ch
    if not os.path.exists(tb): open(tb, "wb").write(gzip.decompress(L.http(L.KG % ch + ".tbi", tag="index_kg" + ch)))
    refs[ch] = L.parse_tbi(open(tb, "rb").read())[ch]
refs = {ch: {ch: refs[ch]} for ch in CHROMS}
def est(ch, a, b): return L.est_bytes(refs[ch], ch, max(a, 1), b)
estS = sum(est(ch, a, b) for ch, v in plan.items() for a, b in v)
print("S intervals", sum(len(v) for v in plan.values()), "Mb", sum(b - a for v in plan.values() for a, b in v) / 1e6, "est MB", estS / 1e6)
# random blocks
rng = random.Random(20261217); blocks = {ch: [] for ch in CHROMS}; Tall = T
budget = float(os.environ.get("U_BUDGET", 330e6)) - estS; spent = 0; cand = []
for ch in CHROMS:
    tr = Tall[Tall.ch == ch]
    for b0 in range(8000000, SIZE19[ch] - 4000000, 1000000):
        if ((tr.s < b0 + 1000000) & (tr.e > b0)).sum() < 5: continue
        if any(a < b0 + 1000000 and b > b0 for a, b in plan.get(ch, [])): continue
        cand.append((ch, b0))
rng.shuffle(cand); chosen = []
for ch, b0 in cand:
    e = est(ch, b0 - FL, b0 + 1000000 + FL)
    if spent + e > budget: continue
    spent += e; chosen.append((ch, b0 - FL, b0 + 1000000 + FL))
    if spent > budget * 0.98: break
print("random blocks", len(chosen), "est MB", spent / 1e6)
json.dump(dict(S=[(ch, a, b) for ch, v in plan.items() for a, b in v], R=chosen, estS=estS, estR=spent), open(SC + "plan.json", "w"))
print("total est MB %.0f; bytes used so far MB %.2f" % ((estS + spent) / 1e6, L.used() / 1e6))
