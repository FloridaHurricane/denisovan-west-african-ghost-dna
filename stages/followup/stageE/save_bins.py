import numpy as np, glob, os
from scipy.stats import hypergeom
SC = "/workspace/ghost-dna/followup/stageE/scratch/"; E = "/workspace/ghost-dna/followup/stageE/results/"
NY, NP = 216, 100; Pm = np.array([hypergeom(NY, k, NP).pmf(np.arange(NP + 1)) for k in range(NY + 1)])
ch = []; beg = []; cls = []; nall = []; nyp = []; nvc = []; nvd = []; C = []; piece = []; binidx = []
sp = {k: [] for k in ("piece", "pos", "arch", "dYRI", "hiconf")}
for pi, f in enumerate(sorted(glob.glob(SC + "reg/*.npz"))):
    z = np.load(f); nb = len(z["n_all"]); b = int(z["beg"]); pos = z["pos"]
    bi = (pos - 1 - b) // 1000 if len(pos) else np.zeros(0, int); c = np.zeros((nb, NP + 1), np.float32)
    if len(pos):
        w = np.where(z["arch"] == 2, 1.0, 0.5); P = Pm[z["dYRI"]]
        for j in np.unique(bi): m = bi == j; c[j] = (w[m, None] * P[m]).sum(0)
        sp["piece"].append(np.full(len(pos), pi, np.int32)); sp["pos"].append(pos.astype(np.int32)); sp["arch"].append(z["arch"]); sp["dYRI"].append(z["dYRI"].astype(np.int16)); sp["hiconf"].append(z["hiconf"])
    ch += [os.path.basename(f).split("_")[0]] * nb; beg += [b + j * 1000 for j in range(nb)]; cls += [str(z["cls"])] * nb; piece += [pi] * nb
    nall.append(z["n_all"]); nyp.append(z["n_yp"]); nvc.append(z["n_vc"]); nvd.append(np.bincount(bi, minlength=nb)[:nb] if len(pos) else np.zeros(nb, int)); C.append(c)
np.savez_compressed(E + "stageE_bins_hg19.npz", chrom=np.array(ch), bin_start=np.array(beg, np.int32), cls=np.array(cls), piece=np.array(piece, np.int32), n_snps=np.concatenate(nall), n_yri_poly=np.concatenate(nyp),
    n_vindija_called=np.concatenate(nvc), n_vindija_derived=np.concatenate(nvd), csfs_proj100=np.concatenate(C))
np.savez_compressed(E + "stageE_vindija_derived_sites_hg19.npz", **{k: np.concatenate(v) for k, v in sp.items()})
print("saved")
