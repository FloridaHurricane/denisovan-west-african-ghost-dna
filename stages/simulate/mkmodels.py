import json
M={}
NAS=[7310,10000,14000,18500,25000]
for na in NAS:
    M[f"base_Na{na}"]={"N_anc":na}
    for tg in [360e3,550e3,625e3,975e3]:
        for f in [0.045,0.11,0.19]:
            M[f"ghost_T{int(tg/1e3)}_f{f}_Na{na}"]={"N_G":25000,"T_g":tg,"T_adm":43e3,"f":f,"N_anc":na}
    for ts in [300e3,550e3]:
        for m in [1e-4,1e-3]:
            M[f"struct_T{int(ts/1e3)}_m{m:g}_Na{na}"]={"T_s":ts,"m":m,"N_anc":na}
json.dump(M,open("models.json","w"),indent=0)
print(len(M))
