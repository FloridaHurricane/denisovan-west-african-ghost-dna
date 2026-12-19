import json, numpy as np
T = "/workspace/ghost-dna/followup/stageT/"; SC = T + "scratch/"
P = json.load(open(SC + "prep_T.json")); hap_id = P["hap_id"]; hap_pop = np.array(P["hap_pop"]); hap_sup = np.array(P["hap_sup"]); idx = {h: i for i, h in enumerate(hap_id)}
def unpack(z):
    H = z["H"]; n = int(z["nhap"])
    return np.unpackbits(H, axis=1)[:, :n] if H.shape[1] != n else H
def load(nm):
    z = np.load(SC + "reg/%s.npz" % nm, allow_pickle=True); return z
