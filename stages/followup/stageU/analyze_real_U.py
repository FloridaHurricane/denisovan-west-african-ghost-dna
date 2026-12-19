# Stage U real data: per-tract divergence statistics for TRACE YRI Ghost tracts on chr18-22 (classes S shared / P YRI-private / O other) and matched random control segments.
import sys, os, glob, json, numpy as np, pandas as pd
sys.path.insert(0, "/workspace/ghost-dna/followup/stageU"); import stats_U as ST
U = "/workspace/ghost-dna/followup/stageU/"; SC = U + "scratch/"
names = json.load(open("/workspace/ghost-dna/followup/stageB/samples_BC.json"))["YRI"]; k_of = {n: i for i, n in enumerate(names)}
T = pd.read_csv(SC + "tracts_chr18_22_hg19.tsv", sep="\t", dtype={"ch": str})
def hidx(h):
    n, hp = h.split(".hap"); return 2 * k_of[n] + int(hp) - 1
T["hi"] = [hidx(h) for h in T.hap]
blocks = []
for f in glob.glob(SC + "reg/*.npz"):
    z = np.load(f); ch = os.path.basename(f).split("_")[0]
    blocks.append(dict(ch=ch, beg=int(z["beg"]), end=int(z["end"]), file=f))
rng = np.random.default_rng(20261217); recs = []; meta = []; CLAIM = set()
CALLS = {}
for (ch, hi), g in T.groupby(["ch", "hi"]): CALLS[(ch, hi)] = (g.s.values, g.e.values)
def any_call(ch, hi, x, y):
    s, e = CALLS.get((ch, hi), (np.array([]), np.array([]))); return bool(((s < y) & (e > x)).any())
tot_ctl = 0
for bi, b in enumerate(sorted(blocks, key=lambda b: (b["ch"], b["beg"]))):
    z = np.load(b["file"]); pos = z["pos"]; nh = int(z["nhap"]); G = np.unpackbits(z["H"], axis=1)[:, :nh].astype(np.int8)
    if len(pos) < 100: continue
    t = T[(T.ch == b["ch"]) & (T.label == "Ghost") & (T.s - ST.FL >= b['beg']) & (T.e + ST.FL <= b['end'])]
    # assign each tract to one block only (the first block that contains it)
    for r in t.itertuples(index=False):
        key = (r.ch, r.hap, r.s)
        if key in CLAIM: continue
        v = ST.tract_stats(pos, G, r.hi, r.s, r.e, nsub=98, rng=rng, cov=(b['beg'], b['end']))
        if v is None: continue
        CLAIM.add(key); recs.append(np.r_[{"S": 0, "P": 1, "O": 2}[r.cls], v, 0.0, r.post, np.nan]); meta.append((r.ch, r.s, r.e, r.hap, r.cls, r.post, bi))
    nlocal = len(t); Ls = t.len.values if len(t) else T[T.label == "Ghost"].len.values
    nctl = max(20, 2 * nlocal); tries = 0; got = 0
    while got < nctl and tries < 40 * nctl:
        tries += 1; hi = int(rng.integers(0, nh)); L = float(rng.choice(Ls)); lo_, hi_ = b['beg'] + ST.FL, b['end'] - ST.FL - L
        if hi_ <= lo_: continue
        x = float(rng.uniform(lo_, hi_)); y = x + L
        if any_call(b["ch"], hi, x, y) or any_call(b["ch"], hi ^ 1, x, y): continue
        v = ST.tract_stats(pos, G, hi, x, y, nsub=98, rng=rng, cov=(b['beg'], b['end']))
        if v is None: continue
        recs.append(np.r_[3, v, 0.0, np.nan, np.nan]); meta.append((b["ch"], x, y, "ctl", "N", np.nan, bi)); got += 1
    tot_ctl += got
R = np.array(recs); M = pd.DataFrame(meta, columns=["ch", "s", "e", "hap", "cls", "post", "block"])
np.savez_compressed(U + "results/real_records.npz", R=R, head=np.array(["cls"] + ST.HEAD + ["truefrac", "post", "t2"]))
M.to_csv(U + "results/real_meta.tsv", sep="\t", index=False)
print("blocks", len(blocks), "tract records", int((R[:, 0] < 3).sum()), "controls", int((R[:, 0] == 3).sum()), M.cls.value_counts().to_dict())
