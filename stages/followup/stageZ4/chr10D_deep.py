# Stage Z4 deep dive on chr10 block D:
# 1. Complete 5-kb spatial map (including 25-34.3 kb)
# 2. Rooted Neighbor-Joining tree (rooted on 3-ape Ancestral outgroup) with 200 bootstrap replicates
# 3. Ballito Bay A (~1,900 BP, KwaZulu-Natal) placement inside modern African D diversity
# 4. Bimodal gap & subgroup structure (San, Mbuti, West AFR, East AFR, Bantu, Middle East D)
import os, sys, json, numpy as np
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z4 = "/workspace/ghost-dna/followup/stageZ4/"
SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
z = np.load(SL + "chr10_D.npz")
a = np.load(Z4 + "ancestral/chr10_D.npz")
d = np.load(Z4 + "den_full/chr10_D.npz")
hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)
sc = hs["score"][Dt.hid]
reg = Dt.reg; pp = Dt.pp; ds = Dt.ds

H_hid = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])][:, Dt.hid]
mem_afr = np.where((sc >= 0.75) & Dt.AFRICANS)[0]
mem_me  = np.where((sc >= 0.75) & Dt.G["MiddleEast"])[0]
nonm_afr = np.where((sc < 0.25) & Dt.AFRICANS)[0]
nonm_ooa = np.where((sc < 0.25) & Dt.G["OutOfAfrica"])[0]

lo38, hi38 = 64664651, 64698911
anc_b38 = int(a["b38"])
poly_map = {int(p) - lo38: (k, ord(str(z["ref"][k])), ord(str(z["alt"][k]))) for k, p in enumerate(z["pos"]) if lo38 <= p <= hi38}

print("=== 1. Complete 5-kb spatial map of chr10_D ===")
bins = list(range(0, hi38 - lo38, 5000)) + [hi38 - lo38 + 1]
print(f"{'Bin(kb)':10s} {'L_cal':>6s} {'ShBD':>5s} {'PrD':>4s} {'PrDen':>6s} {'HFix':>5s} {'DancA':>5s} {'d_BB':>6s} {'d_BD':>6s} {'d_AD':>6s} {'d_BA':>6s}")
for b0, b1 in zip(bins[:-1], bins[1:]):
    lcal = sh = prb = danc = 0
    prden = hfix = s_bb = s_bd = s_ad = s_ba = 0.0
    for off in range(b0, b1):
        i_anc = (lo38 + off) - anc_b38; i_den = off
        if i_den >= len(d["gt"]) or i_anc >= len(a["anc"]): continue
        if d["gt"][i_den] < 0 or d["gq"][i_den] < 30 or a["conf"][i_anc] < 2: continue
        hr = int(a["h"][i_anc]); dr = int(d["ref"][i_den])
        if hr == 0 or hr != dr: continue
        ab = int(a["anc"][i_anc])
        lcal += 1
        dg = float(d["gt"][i_den]) / 2.0
        if off in poly_map:
            k, gr, ga = poly_map[off]
            if d["gt"][i_den] > 0 and int(d["alt"][i_den]) != ga: continue
            if ab != gr and ab != ga: continue
            flip = (ab == ga)
            pb = float(H_hid[k, mem_afr].mean()); pa = float(H_hid[k, nonm_afr].mean())
            if flip: pb = 1 - pb; pa = 1 - pa; dd = 1 - dg
            else: dd = dg
            s_bb += 2 * pb * (1 - pb) * (len(mem_afr) / (len(mem_afr) - 1))
            s_bd += pb*(1-dd) + (1-pb)*dd
            s_ad += pa*(1-dd) + (1-pa)*dd
            s_ba += pb*(1-pa) + (1-pb)*pa
            if pa < 0.05 and pb >= 0.80 and dd >= 0.5: sh += 1
            if pa < 0.05 and pb >= 0.80 and dd == 0.0: prb += 1
            if pa >= 0.80 and pb < 0.05 and dd == 0.0: danc += 1
        elif d["gt"][i_den] > 0:
            da = int(d["alt"][i_den])
            if ab != dr and ab != da: continue
            if ab == dr: prden += dg; s_bd += dg; s_ad += dg
            elif ab == da: hfix += dg; s_bd += dg; s_ad += dg
    print(f"{b0/1e3:4.1f}-{b1/1e3:4.1f}  {lcal:6d} {sh:5d} {prb:4d} {prden:6.1f} {hfix:5.1f} {danc:5d} {1e4*s_bb/max(1,lcal):6.1f} {1e4*s_bd/max(1,lcal):6.1f} {1e4*s_ad/max(1,lcal):6.1f} {1e4*s_ba/max(1,lcal):6.1f}")

# Build full polarized allele matrix over all callable variable sites in [lo38, hi38]
# Include: Ancestral (all 0), Altai Denisovan, Vindija Neanderthal (at gnomAD sites), representative African D, Middle East D, ordinary AFR, ordinary EUR/EAS/Papuan
# First check if we have Vindija in chr10_D.npz (yes, z["vin"] at gnomAD sites!)
sites = []
for off in range(hi38 - lo38 + 1):
    i_anc = (lo38 + off) - anc_b38; i_den = off
    if i_den >= len(d["gt"]) or i_anc >= len(a["anc"]): continue
    if d["gt"][i_den] < 0 or d["gq"][i_den] < 30 or a["conf"][i_anc] < 2: continue
    hr = int(a["h"][i_anc]); dr = int(d["ref"][i_den])
    if hr == 0 or hr != dr: continue
    ab = int(a["anc"][i_anc])
    dg = float(d["gt"][i_den]) / 2.0
    if off in poly_map:
        k, gr, ga = poly_map[off]
        if d["gt"][i_den] > 0 and int(d["alt"][i_den]) != ga: continue
        if ab != gr and ab != ga: continue
        flip = (ab == ga)
        dd = (1.0 - dg) if flip else dg
        vg = float(z["vin"][k]) / 2.0 if z["vin"][k] >= 0 else np.nan
        vd = (1.0 - vg) if (flip and not np.isnan(vg)) else vg
        sites.append((off, k, flip, dd, vd))
    elif d["gt"][i_den] > 0:
        da = int(d["alt"][i_den])
        if ab != dr and ab != da: continue
        flip = (ab == da)
        dd = (1.0 - dg) if flip else dg
        sites.append((off, -1, flip, dd, np.nan))

S = len(sites)
print(f"\nTotal polarized variable callable sites in chr10_D: {S}")

# Helper to get derived vector for any haplotype index in hid-space
def get_vec(hi_idx):
    v = np.zeros(S, dtype=np.float32)
    for j, (off, k, flip, dd, vd) in enumerate(sites):
        if k >= 0:
            val = float(H_hid[k, hi_idx])
            v[j] = (1.0 - val) if flip else val
        else:
            v[j] = 1.0 if flip else 0.0
    return v

den_vec = np.array([s[3] for s in sites], dtype=np.float32)
anc_vec = np.zeros(S, dtype=np.float32)

# Check per-population African D diversity & distance to Denisovan!
print("\n=== 2. Sub-population breakdown of African D & Middle East D ===")
D_pops = {}
for idx in np.where(sc >= 0.75)[0]:
    p = str(pp[idx])
    D_pops.setdefault(p, []).append(idx)

# Matrix of ALL African D + Middle East D haplotypes
all_D_idx = np.concatenate([mem_afr, mem_me])
M_D = np.array([get_vec(i) for i in all_D_idx]) # nD x S
dist_D_den = np.abs(M_D - den_vec[None, :]).sum(1)
print(f"All African D (n={len(mem_afr)}): dist to Altai Den mean={dist_D_den[:len(mem_afr)].mean():.2f}, std={dist_D_den[:len(mem_afr)].std():.2f}, min={dist_D_den[:len(mem_afr)].min():.1f}, max={dist_D_den[:len(mem_afr)].max():.1f}")
print(f"Middle East D (n={len(mem_me)}): dist to Altai Den mean={dist_D_den[len(mem_afr):].mean():.2f}, min={dist_D_den[len(mem_afr):].min():.1f}, max={dist_D_den[len(mem_afr):].max():.1f}")

# Check core (15-34.3 kb) separately!
core_mask = np.array([s[0] >= 15000 for s in sites])
L_core = sum(1 for off in range(15000, hi38 - lo38 + 1) if off < len(d["gt"]) and (lo38+off-anc_b38) < len(a["anc"]) and d["gt"][off]>=0 and d["gq"][off]>=30 and a["conf"][lo38+off-anc_b38]>=2 and a["h"][lo38+off-anc_b38]==d["ref"][off])
d_core_BD = float(np.abs(M_D[:len(mem_afr), core_mask] - den_vec[None, core_mask]).sum(1).mean())
pB_core = M_D[:len(mem_afr), core_mask].mean(0)
d_core_BB = float(np.sum(2 * pB_core * (1 - pB_core) * (len(mem_afr)/(len(mem_afr)-1))))
ordA_mat = np.array([get_vec(i) for i in np.random.default_rng(1).choice(nonm_afr, 200, replace=False)])
d_core_AD = float(np.abs(ordA_mat[:, core_mask] - den_vec[None, core_mask]).sum(1).mean())
print(f"\nCore 15-34.3 kb (L_cal={L_core} bp):")
print(f"  diffs(D, D)   = {d_core_BB:.2f} ({1e4*d_core_BB/L_core:.2f}/10kb) -> TMRCA = {d_core_BB/L_core/(2*0.5e-9)/1e3:.0f} ka")
print(f"  diffs(D, Den) = {d_core_BD:.2f} ({1e4*d_core_BD/L_core:.2f}/10kb) -> T_split = {(d_core_BD/L_core/(2*0.5e-9))/1e3 + 32.5:.0f} ka")
print(f"  diffs(A, Den) = {d_core_AD:.2f} ({1e4*d_core_AD/L_core:.2f}/10kb) -> T_split = {(d_core_AD/L_core/(2*0.5e-9))/1e3 + 32.5:.0f} ka")

# === 3. Rooted Neighbor-Joining tree + 200-replicate bootstrap ===
# Representative taxa: Ancestral (outgroup), Altai Denisovan, 12 diverse African D copies (San, Mbuti, Biaka, BantuKenya, Yoruba, Mandenka, LWK, YRI, ESN, GWD, MSL), 2 Middle East D, 6 ordinary African non-D, 2 ordinary Eurasian
rng = np.random.default_rng(7)
rep_names = ["Ancestral (3-ape)", "Altai Denisovan"]
rep_vecs = [anc_vec, den_vec]
rep_groups = ["outgroup", "denisovan"]

def add_rep(label, idxs, k, grp):
    if len(idxs) == 0: return
    # pick k most mutually diverse or random
    pick = rng.choice(idxs, min(k, len(idxs)), replace=False)
    for j, idx in enumerate(pick):
        rep_names.append(f"{label}_{j+1}")
        rep_vecs.append(get_vec(idx))
        rep_groups.append(grp)

for pop_name, k in [("San", 2), ("Mbuti", 2), ("Biaka", 2), ("BantuKenya", 2), ("YRI", 2), ("LWK", 2), ("GWD", 2), ("Mandenka", 1)]:
    idxs = [i for i in mem_afr if str(pp[i]) == pop_name]
    add_rep(f"D_{pop_name}", idxs, k, "African_D")
add_rep("D_MiddleEast", mem_me, 2, "MiddleEast_D")
for pop_name, k in [("San", 1), ("Mbuti", 1), ("YRI", 2), ("LWK", 2)]:
    idxs = [i for i in nonm_afr if str(pp[i]) == pop_name]
    add_rep(f"Ord_{pop_name}", idxs, k, "Ordinary_AFR")
add_rep("Ord_EUR", np.where((sc < 0.25) & Dt.G["EUR"])[0], 2, "Ordinary_OOA")
add_rep("Ord_Papuan", np.where((sc < 0.25) & Dt.G["Papuan"])[0], 2, "Ordinary_OOA")

X = np.array(rep_vecs, dtype=np.float32) # N x S
N = len(rep_names)

# Simple Neighbor-Joining implementation returning bipartitions (clades) when rooted at index 0 (Ancestral)
def nj_clades(D_mat):
    n = D_mat.shape[0]
    D = D_mat.astype(np.float64).copy()
    active = list(range(n))
    members = {i: frozenset([i]) for i in range(n)}
    edges = [] # (node_members, branch_len)
    nxt = n
    while len(active) > 2:
        m = len(active)
        idx = np.array(active)
        sub = D[np.ix_(idx, idx)]
        r = sub.sum(1)
        Q = (m - 2) * sub - r[:, None] - r[None, :]
        np.fill_diagonal(Q, np.inf)
        a_i, b_i = np.unravel_index(np.argmin(Q), Q.shape)
        u, v = active[a_i], active[b_i]
        duv = D[u, v]
        lu = 0.5 * duv + (r[a_i] - r[b_i]) / (2 * (m - 2))
        lv = duv - lu
        lu = max(0.0, lu); lv = max(0.0, lv)
        edges.append((members[u], lu))
        edges.append((members[v], lv))
        # expand D
        new_D = np.zeros((nxt + 1, nxt + 1), dtype=np.float64)
        new_D[:nxt, :nxt] = D
        for w in active:
            if w in (u, v): continue
            dw = max(0.0, 0.5 * (D[u, w] + D[v, w] - duv))
            new_D[nxt, w] = new_D[w, nxt] = dw
        D = new_D
        members[nxt] = members[u] | members[v]
        active = [w for w in active if w not in (u, v)] + [nxt]
        nxt += 1
    u, v = active
    edges.append((members[u], max(0.0, D[u, v])))
    # Convert unrooted bipartitions to clades not containing root (0)
    all_set = frozenset(range(n))
    clades = set()
    for mem_s, bl in edges:
        c = (all_set - mem_s) if 0 in mem_s else mem_s
        if 1 < len(c) < n - 1: clades.add(c)
    return clades, edges

D_full = np.abs(X[:, None, :] - X[None, :, :]).sum(2)
clades_full, edges_full = nj_clades(D_full)

D_set = frozenset(i for i, g in enumerate(rep_groups) if g in ("African_D", "MiddleEast_D"))
D_plus_Den = D_set | frozenset([1])
ord_set = frozenset(i for i, g in enumerate(rep_groups) if g in ("Ordinary_AFR", "Ordinary_OOA"))

print("\n=== 3. Rooted Neighbor-Joining Tree (full 34.3 kb) ===")
print("Is (All D + Altai Denisovan) a monophyletic clade?", D_plus_Den in clades_full)
print("Is (All D) monophyletic (sister to Altai Denisovan)?", D_set in clades_full)
print("Is (Ordinary Humans) a monophyletic clade?", ord_set in clades_full)

# Bootstrap 200 replicates!
boot_D_Den = 0; boot_D_mono = 0; boot_Den_inside_D = 0; boot_ord = 0
for b in range(200):
    si = rng.integers(0, S, size=S)
    Xb = X[:, si]
    Db = np.abs(Xb[:, None, :] - Xb[None, :, :]).sum(2)
    cl, _ = nj_clades(Db)
    if D_plus_Den in cl: boot_D_Den += 1
    if D_set in cl: boot_D_mono += 1
    if ord_set in cl: boot_ord += 1
    # Check if Denisovan (1) forms a clade with a STRICT subset of D_set (nesting!)
    nested = any((1 in c) and (c - {1}).issubset(D_set) and len(c - {1}) < len(D_set) and len(c - {1}) >= 1 for c in cl)
    if nested: boot_Den_inside_D += 1

print(f"Bootstrap (200 reps):")
print(f"  (All D + Altai Denisovan) clade: {boot_D_Den}/200 ({boot_D_Den/2:.1f}%)")
print(f"  (All D) monophyletic (Denisovan OUTSIDE African D): {boot_D_mono}/200 ({boot_D_mono/2:.1f}%)")
print(f"  Altai Denisovan NESTED inside African D: {boot_Den_inside_D}/200 ({boot_Den_inside_D/2:.1f}%)")
print(f"  (Ordinary Humans) clade: {boot_ord}/200 ({boot_ord/2:.1f}%)")

# Also check core 15-34.3 kb bootstrap!
Xc = X[:, core_mask]; Sc = Xc.shape[1]
b_c_DD = b_c_mono = b_c_nest = 0
for b in range(200):
    si = rng.integers(0, Sc, size=Sc)
    Db = np.abs(Xc[:, si][:, None, :] - Xc[:, si][None, :, :]).sum(2)
    cl, _ = nj_clades(Db)
    if D_plus_Den in cl: b_c_DD += 1
    if D_set in cl: b_c_mono += 1
    if any((1 in c) and (c - {1}).issubset(D_set) and 1 <= len(c - {1}) < len(D_set) for c in cl): b_c_nest += 1
print(f"Bootstrap CORE 15-34.3 kb (200 reps): (D+Den)={b_c_DD/2:.1f}%, D-monophyletic={b_c_mono/2:.1f}%, Den-nested-in-D={b_c_nest/2:.1f}%")

# === 4. Ballito Bay A (~1,900 BP, South Africa) check ===
print("\n=== 4. Ballito Bay A placement inside modern African D ===")
baa = json.load(open("/workspace/ghost-dna/followup/stageZ1/results/reads/baa001-dr.json"))
dsites = json.load(open("/workspace/ghost-dna/followup/stageZ1/results/D_sites_hg19_hg38.json"))
pos_to_k = {int(p): k for k, p in enumerate(z["pos"])}
baa_obs = baa["obs"]
# For each of the 83 D-diagnostic sites, compute Ballito Bay A D-allele fraction vs modern African D freq!
n_baa_D = 0; n_baa_het = 0; n_baa_O = 0; het_or_O_sites = []
for s in dsites:
    p19_str = str(s["hg19"])
    if p19_str not in baa_obs: continue
    ob = baa_obs[p19_str]
    tot = ob["D"] + ob["O"]
    if tot < 5: continue
    fD = ob["D"] / tot
    k = pos_to_k.get(s["pos"])
    # check modern African D frequency of Dallele at this site
    if k is not None:
        is_alt = (s["Dallele"] == str(z["alt"][k]))
        mod_fD = float(H_hid[k, mem_afr].mean()) if is_alt else float(1.0 - H_hid[k, mem_afr].mean())
        den_g = int(z["den"][k])
        den_has_D = (den_g / 2.0) if is_alt else (1.0 - den_g / 2.0) if den_g >= 0 else -1
    else:
        mod_fD = -1; den_has_D = -1
    if fD >= 0.85: n_baa_D += 1
    elif fD <= 0.15: n_baa_O += 1; het_or_O_sites.append((s["pos"], ob["D"], ob["O"], round(mod_fD,3), den_has_D))
    else: n_baa_het += 1; het_or_O_sites.append((s["pos"], ob["D"], ob["O"], round(mod_fD,3), den_has_D))
print(f"Ballito Bay A at 83 D-diagnostic sites (cov>=5): hom-D={n_baa_D}, het(D/O)={n_baa_het}, hom-O={n_baa_O}")
print("Sites where Ballito Bay A has O reads (hg38, D_reads, O_reads, mod_African_D_freq, Den_has_D):")
for x in het_or_O_sites: print(" ", x)

# Save detailed JSON for plotting & README
out = dict(
    bootstrap_full=dict(D_plus_Den=boot_D_Den/2, D_monophyletic=boot_D_mono/2, Den_nested_in_D=boot_Den_inside_D/2, Ord_clade=boot_ord/2),
    bootstrap_core=dict(D_plus_Den=b_c_DD/2, D_monophyletic=b_c_mono/2, Den_nested_in_D=b_c_nest/2),
    core_15_34kb=dict(L_cal=L_core, diffs_BB=round(d_core_BB,2), diffs_BD=round(d_core_BD,2), diffs_AD=round(d_core_AD,2),
                      tmrca_ka=round(d_core_BB/L_core/(2*0.5e-9)/1e3,1), tsplit_BD_ka=round((d_core_BD/L_core/(2*0.5e-9))/1e3+32.5,1),
                      tsplit_AD_ka=round((d_core_AD/L_core/(2*0.5e-9))/1e3+32.5,1)),
    ballito_bay_A=dict(hom_D=n_baa_D, het_DO=n_baa_het, hom_O=n_baa_O, non_homD_sites=het_or_O_sites),
    rep_names=rep_names, rep_groups=rep_groups, D_matrix=D_full.tolist()
)
json.dump(out, open(Z4 + "results/chr10D_tree_detail.json", "w"), indent=2)
