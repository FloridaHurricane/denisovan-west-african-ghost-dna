# Stage Y2 shared code (UNTESTED-HYPOTHESIS WORK): re-uses the FIXED liftover and range reader of stageY/ylib.py, with its own paths/log, plus a hard per-request and per-stage byte guard.
import sys, os, json, numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2"); os.environ.setdefault("MKL_NUM_THREADS", "2")
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY"); import ylib as Yl
L = Yl.L; Y2 = "/workspace/ghost-dna/followup/stageY2/"; SC = Y2 + "scratch/"
Yl.Y = Y2; Yl.SC = SC; L.LOG = Y2 + "bytes_Y2.log"; HARD = float(os.environ.get("Y2_LIMIT", 0.195e9)); L.LIMIT = HARD
os.makedirs(SC + "idx", exist_ok=True); os.makedirs(Y2 + "archaic", exist_ok=True)
_orig = L.http
CAP_REQ = float(os.environ.get("Y2_CAP_REQ", 7.0e6))
class Guard(Exception): pass
def guarded(url, a=None, b=None, tag="x"):
    n = (b - a + 1) if (a is not None and b is not None) else 0
    if n > CAP_REQ: raise Guard("request %s of %d bytes exceeds per-request cap %d" % (tag, n, CAP_REQ))
    if L.used() + n > HARD: raise Guard("stage cap: used %d + request %d > %d" % (L.used(), n, HARD))
    return _orig(url, a, b, tag) if (a is not None or b is not None) else _orig(url, tag=tag)
L.http = guarded
def used_mb(): return L.used() / 1e6
LOCI = {l["name"]: l for l in json.load(open("/workspace/ghost-dna/followup/stageY/results/loci_fetch.json"))}
SLICES = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
if os.path.exists(Y2 + "results/baseline_windows.json"):
    for w in json.load(open(Y2 + "results/baseline_windows.json"))["chosen"]: LOCI[w["name"]] = dict(ch=w["ch"], b38=w["b38"], e38=w["e38"], name=w["name"])
def arch_plan(name):
    l = LOCI[name]; s19, e19, bb = Yl.hg19_span(l["ch"], l["b38"], l["e38"]); return l, s19, e19, bb
def arch_est(name):
    l, s19, e19, bb = arch_plan(name); return {t: L.est_bytes(Yl.tbi(t, l["ch"]), l["ch"], s19, e19) for t in Yl.ARCH}
def fetch_arch(name):
    fn = Y2 + "archaic/%s.npz" % name
    if os.path.exists(fn): return fn, "exists"
    l, s19, e19, bb = arch_plan(name); ch = l["ch"]; z = np.load((SC + "reg/" if name.startswith("rnd_") else SLICES) + name + ".npz"); pos = z["pos"]; ref = z["ref"]; alt = z["alt"]
    bq = bb[np.argsort(bb[:, 1])]; p19 = np.full(len(pos), -1, np.int64)
    for i, p in enumerate(pos):
        q0 = int(p) - 1; j = np.searchsorted(bq[:, 1], q0, "right") - 1
        if j >= 0 and q0 < bq[j, 1] + bq[j, 2]: p19[i] = bq[j, 0] + q0 - bq[j, 1] + 1
    where = {int(p): i for i, p in enumerate(p19) if p > 0}; R = dict(pos=pos, pos19=p19, s19=s19, e19=e19); msg = []
    for t in Yl.ARCH:
        a = np.full(len(pos), -1, np.int8); gq = np.full(len(pos), -1, np.float32)
        for p, f in Yl.stream(Yl.ARCH[t], Yl.tbi(t, ch), ch, s19, e19, "%s_%s" % (t, name)):
            d = dict(zip(f[8].split(b":"), f[9].split(b":"))); gt = d.get(b"GT", b".").decode()
            if "." in gt: continue
            i = where.get(p)
            if i is None: continue
            als = [f[3].decode()] + [x for x in f[4].decode().split(",") if x != "."]
            try: gg = [als[int(x)] for x in gt.replace("|", "/").split("/")]
            except: continue
            if any(x not in (str(ref[i]), str(alt[i])) for x in gg): continue
            a[i] = sum(x == str(alt[i]) for x in gg)
            try: gq[i] = float(d.get(b"GQ", b"-1"))
            except: pass
        R[t] = a; R[t + "_gq"] = gq; msg.append("%s %d/%d" % (t, int((a >= 0).sum()), len(pos)))
    np.savez_compressed(fn, **R); return fn, "ok " + "; ".join(msg)
