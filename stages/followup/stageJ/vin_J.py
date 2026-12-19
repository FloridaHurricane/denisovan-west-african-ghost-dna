# Stage J Vindija check (UNTESTED-HYPOTHESIS WORK): do hmmix ghost-group calls carry Neanderthal (Vindija33.19) derived alleles more than non-called sequence?
# Streams Vindija only over the merged hmmix calls (outgroup NA, YRI+GWD) on chr20 and chr21 plus an equal length of random non-called control sequence.
import sys, os, json, glob, numpy as np
sys.path.insert(0, "/workspace/ghost-dna/followup/stageE"); import elib as L
J = "/workspace/ghost-dna/followup/stageJ/"; SC = J + "scratch/"; L.LOG = J + "bytes_J.log"; L.LIMIT = float(os.environ.get("J_LIMIT", 2.6e9))
import gzip
CHS = {"20": 63025520, "21": 48129895}; NIND = 20
D = json.load(open(J + "results/stageJ_real_segments_NA.json")); seg = D["segments"]
def vidx(ch):
    t = SC + "idx/vin%s.tbi" % ch
    if not os.path.exists(t): open(t + ".tmp", "wb").write(gzip.decompress(L.http(L.VIN % ch + ".tbi", tag="index_vin" + ch))); os.replace(t + ".tmp", t)
    return L.parse_tbi(open(t, "rb").read())
def vin_gts(ch, beg, end, refs):
    v1, vl = L.start_voff(refs, ch, beg, end); out = {}
    if v1 is None: return out
    for l in L.fetch_until(L.VIN % ch, v1, vl, end, "vin_%s_%d" % (ch, beg)).split(b"\n"):
        f = l.split(b"\t", 10)
        if len(f) < 10: continue
        try: p = int(f[1])
        except: continue
        if p <= beg: continue
        if p > end: break
        gt = f[9].split(b":", 1)[0].decode()
        if "." in gt: continue
        als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
        try: out[p] = [als[int(x)] for x in gt.replace("|", "/").split("/")]
        except: pass
    return out
rng = np.random.default_rng(5); res = {"called": [0, 0], "control": [0, 0]}; per = []
for ch, n in CHS.items():
    fs = sorted(glob.glob(SC + "reg/%s_*.npz" % ch), key=lambda f: int(f.split("_")[-1][:-4])); Z = [np.load(f, allow_pickle=True) for f in fs]
    pos = np.concatenate([z["pos"] for z in Z]).astype(np.int64); T = np.concatenate([np.unpackbits(z["T"], axis=1)[:, :2 * NIND] for z in Z]); oN = np.concatenate([z["outNA"] for z in Z]); der = np.concatenate([z["der"] for z in Z])
    iv = sorted([(s, e) for h, c, s, e, p in seg if c == "chr" + ch]); M = []
    for s, e in iv:
        if M and s <= M[-1][1] + 20000: M[-1][1] = max(M[-1][1], e)
        else: M.append([s, e])
    cm = np.zeros(n // 1000 + 1, bool)
    for s, e in M: cm[s // 1000:(e + 999) // 1000] = True
    callable_ = np.zeros(n // 1000 + 1, bool); callable_[pos // 1000] = True
    tot = sum(e - s for s, e in M); ctrl = []; cand = np.nonzero(callable_ & ~cm)[0]; got = 0
    while got < tot:
        k = int(rng.choice(cand)); L_ = int(rng.choice([e - s for s, e in M]))
        if cm[k:k + L_ // 1000 + 1].any() or not callable_[k:k + L_ // 1000 + 1].all(): continue
        ctrl.append([k * 1000, k * 1000 + L_]); got += L_
    refs = vidx(ch)
    for kind, ivs in (("called", M), ("control", ctrl)):
        for s, e in ivs:
            try: g = vin_gts(ch, s, e, refs)
            except L.BudgetStop: print("BUDGET STOP"); break
            sel = np.nonzero((pos > s) & (pos <= e) & ~oN)[0]
            for j in sel:
                gg = g.get(int(pos[j]))
                if gg is None: continue
                vd = (gg[0] == der[j]) or (gg[1] == der[j])
                if kind == "called":
                    hs = [h for h, c, a, b, p in seg if c == "chr" + ch and a <= pos[j] < b and T[j, h]]
                    if not hs: continue        # private variant inside merged calls but not on a called haplotype: skip
                else:
                    if not T[j].any(): continue
                res[kind][0] += int(vd); res[kind][1] += 1
    print(ch, res, "bytes %.3f GB" % (L.used() / 1e9), flush=True)
out = dict(res, share_called=res["called"][0] / max(res["called"][1], 1), share_control=res["control"][0] / max(res["control"][1], 1), bytes_total_stageJ=L.used())
json.dump(out, open(J + "results/stageJ_vindija_check.json", "w"), indent=1); print(out)
