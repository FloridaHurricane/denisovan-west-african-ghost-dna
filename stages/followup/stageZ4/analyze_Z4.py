# Stage Z4: Local family-tree direction test, exact callable-bp molecular clock, and derived-allele balance.
# UNTESTED HYPOTHESIS WORK. Open data only. <= 2 CPU threads.
import os, sys, json, numpy as np
os.environ["OMP_NUM_THREADS"] = "2"; os.environ["OPENBLAS_NUM_THREADS"] = "2"
sys.path.insert(0, "/workspace/ghost-dna/followup/stageY2"); import detector as Dt

Z4 = "/workspace/ghost-dna/followup/stageZ4/"
SL = "/workspace/ghost-dna/followup/stageY/haplotype_slices/"
Y2 = "/workspace/ghost-dna/followup/stageY2/"

MU_MAIN = 0.5e-9      # standard human rate: 0.5e-9 / bp / yr (1.25e-8 / 25 yr or 1.45e-8 / 29 yr)
MU_LOW  = 1.25e-8 / 29 # 0.431e-9 / bp / yr (sensitivity bound)
T_DEN_KA = 65.0        # Altai Denisovan fossil age ~50-80 ka (midpoint 65 ka)

targets = json.load(open(Z4 + "results/targets.json"))
A_y2 = json.load(open(Y2 + "results/stageY2_block_archaic.json"))

def analyze_block(nm, ch, b38, e38, s19, e19, block_label, mem_idx, nonm_afr_idx, nonm_ooa_idx, H_hid, pos_hid, ref_hid, alt_hid, pos19_hid, tract_lo, tract_hi, anc_z, den_z):
    # Determine exact hg38 - hg19 offset inside tract
    in_t = (pos_hid >= tract_lo) & (pos_hid <= tract_hi) & (pos19_hid > 0)
    offsets = pos_hid[in_t] - pos19_hid[in_t]
    vals, cnts = np.unique(offsets, return_counts=True)
    delta = int(vals[np.argmax(cnts)])
    offset_frac = float(cnts.max() / cnts.sum())

    # Build callable mask over [tract_lo, tract_hi] (hg38)
    anc_b38 = int(anc_z["b38"])
    anc_h = anc_z["h"]; anc_base = anc_z["anc"]; anc_conf = anc_z["conf"]
    den_s19 = int(den_z["s19"]); den_e19 = int(den_z["e19"])
    den_gt = den_z["gt"]; den_ref = den_z["ref"]; den_alt = den_z["alt"]; den_gq = den_z["gq"]

    lo38 = max(tract_lo, anc_b38, den_s19 + delta)
    hi38 = min(tract_hi, int(anc_z["e38"]), den_e19 + delta)
    L_span = hi38 - lo38 + 1

    i_anc = np.arange(lo38 - anc_b38, hi38 - anc_b38 + 1)
    i_den = np.arange(lo38 - delta - den_s19, hi38 - delta - den_s19 + 1)

    h_ref = anc_h[i_anc]
    a_base = anc_base[i_anc]
    a_conf = anc_conf[i_anc]
    d_gt = den_gt[i_den]
    d_ref = den_ref[i_den]
    d_alt = den_alt[i_den]
    d_gq = den_gq[i_den]

    # High-confidence callable bases: Denisovan called GQ>=30, >=2 apes agree on ancestral base, hg38_ref == hg19_den_ref
    call_mask = (d_gt >= 0) & (d_gq >= 30) & (a_conf >= 2) & (d_ref > 0) & ((h_ref == 0) | (h_ref == d_ref))
    L_call = int(call_mask.sum())

    # Map gnomAD polymorphic sites into [0, L_span)
    poly_in = np.where((pos_hid >= lo38) & (pos_hid <= hi38))[0]
    poly_map = {}
    for k in poly_in:
        off = int(pos_hid[k]) - lo38
        if not call_mask[off]: continue
        r_ord = ord(str(ref_hid[k]).upper()); a_ord = ord(str(alt_hid[k]).upper())
        ref_use = int(h_ref[off]) if int(h_ref[off]) > 0 else int(d_ref[off])
        if r_ord != ref_use: continue
        poly_map[off] = (k, r_ord, a_ord)

    # Identify all variable callable sites (either polymorphic in gnomAD OR alt in Altai Denisovan)
    den_alt_offs = np.where(call_mask & (d_gt > 0))[0]
    all_var_offs = sorted(set(poly_map.keys()) | set(int(x) for x in den_alt_offs))

    # Build allele matrices at all_var_offs:
    # For each site, polarize as derived (1) vs ancestral (0) using a_base[off]!
    # Skip rare triallelic sites where a_base is neither ref nor alt (or den_alt differs from gnomad_alt).
    n_var = len(all_var_offs)
    # Sample up to 200 nonm_afr and 200 nonm_ooa for pairwise stats (deterministic)
    rng = np.random.default_rng(42)
    ordA = rng.choice(nonm_afr_idx, min(200, len(nonm_afr_idx)), replace=False)
    ordO = rng.choice(nonm_ooa_idx, min(200, len(nonm_ooa_idx)), replace=False)

    # Collect per-site derived frequencies and allele vectors
    # Vectors: B_mat (sites x n_mem), A_mat (sites x n_ordA), O_mat (sites x n_ordO), den_der (sites,) in {0, 0.5, 1.0}
    B_rows = []; A_rows = []; O_rows = []; den_rows = []; site_pos = []; in_gnomad = []
    skipped_tri = 0
    for off in all_var_offs:
        ab = int(a_base[off])
        rb = int(h_ref[off]) if int(h_ref[off]) > 0 else int(d_ref[off])
        has_g = off in poly_map
        has_d = int(d_gt[off]) > 0
        if has_g:
            k, g_ref, g_alt = poly_map[off]
            if has_d and int(d_alt[off]) != g_alt:
                skipped_tri += 1; continue
            alt_b = g_alt
        else:
            alt_b = int(d_alt[off])
        if ab != rb and ab != alt_b:
            skipped_tri += 1; continue
        # derived = 1 if allele != ab
        # if ab == rb: H=0 is anc(0), H=1 is der(1); den_der = d_gt / 2.0
        # if ab == alt_b: H=0 is der(1), H=1 is anc(0); den_der = 1.0 - d_gt / 2.0
        flip = (ab == alt_b)
        if has_g:
            hb = H_hid[k, mem_idx].astype(np.float32)
            ha = H_hid[k, ordA].astype(np.float32)
            ho = H_hid[k, ordO].astype(np.float32)
            if flip:
                hb = 1.0 - hb; ha = 1.0 - ha; ho = 1.0 - ho
        else:
            val = 1.0 if flip else 0.0
            hb = np.full(len(mem_idx), val, dtype=np.float32)
            ha = np.full(len(ordA), val, dtype=np.float32)
            ho = np.full(len(ordO), val, dtype=np.float32)
        dg = float(d_gt[off]) / 2.0
        dd = (1.0 - dg) if flip else dg
        B_rows.append(hb); A_rows.append(ha); O_rows.append(ho); den_rows.append(dd)
        site_pos.append(lo38 + off); in_gnomad.append(has_g)

    B = np.array(B_rows, dtype=np.float32)  # S x nB
    A = np.array(A_rows, dtype=np.float32)  # S x nA
    O = np.array(O_rows, dtype=np.float32)  # S x nO
    den_v = np.array(den_rows, dtype=np.float32) # S
    in_g = np.array(in_gnomad, dtype=bool)
    L_eff = L_call - skipped_tri

    # Pairwise divergence per callable bp (and per 10 kb):
    # For binary vectors u, v: mean |u - v| across all sites, divided by L_eff
    # Note: for heterozygous Denisovan (0.5), |u - 0.5| = 0.5 regardless of u in {0,1}, which is the exact expected difference to a random Denisovan chromosome!
    pB = B.mean(1); pA = A.mean(1); pO = O.mean(1)
    # Within-block pi (exact unbiased pairwise): sum 2*p*(1-p)*n/(n-1) / L_eff
    nB = B.shape[1]; nA = A.shape[1]
    diffs_BB = float(np.sum(2.0 * pB * (1.0 - pB) * (nB / max(1, nB - 1))))
    diffs_AA = float(np.sum(2.0 * pA * (1.0 - pA) * (nA / max(1, nA - 1))))
    # Block vs Denisovan: mean over Block haps of sum |hb - den_v|
    per_hap_B_den = np.abs(B - den_v[:, None]).sum(0)
    diffs_B_den = float(per_hap_B_den.mean())
    diffs_B_den_min = float(per_hap_B_den.min())
    diffs_B_den_max = float(per_hap_B_den.max())
    # Ordinary AFR vs Denisovan
    diffs_A_den = float(np.abs(A - den_v[:, None]).sum(0).mean())
    # Block vs Ordinary AFR
    diffs_B_A = float(np.sum(pB * (1.0 - pA) + (1.0 - pB) * pA))

    d_BB = diffs_BB / L_eff
    d_AA = diffs_AA / L_eff
    d_B_den = diffs_B_den / L_eff
    d_A_den = diffs_A_den / L_eff
    d_B_A = diffs_B_A / L_eff

    # Clock ages (ka)
    def ka(d, mu, fossil_ka=0.0): return (d / (2.0 * mu) + fossil_ka / 2.0) / 1e3
    tmrca_B_ka = ka(d_BB, MU_MAIN)
    tsplit_B_den_ka = ka(d_B_den, MU_MAIN, T_DEN_KA * 1e3)
    tsplit_B_den_lowmu = ka(d_B_den, MU_LOW, T_DEN_KA * 1e3)
    tsplit_A_den_ka = ka(d_A_den, MU_MAIN, T_DEN_KA * 1e3)
    t_AA_ka = ka(d_AA, MU_MAIN)
    t_B_A_ka = ka(d_B_A, MU_MAIN)
    # Self-calibrated ratio: T_split(B, Den) / T_split(ordAFR, Den)
    rel_split = tsplit_B_den_ka / tsplit_A_den_ka if tsplit_A_den_ka > 0 else None

    # UNBIASED DERIVED-ALLELE BALANCE (rare in ordinary non-block: pA < 0.05 and pO < 0.05)
    rare_bg = (pA < 0.05) & (pO < 0.05)
    # 1. Shared exclusively by (Block + Denisovan): pB >= 0.80, den_v >= 0.5, rare_bg
    n_shared_BD = int((rare_bg & (pB >= 0.80) & (den_v >= 0.5)).sum())
    n_shared_BD_hom = int((rare_bg & (pB >= 0.80) & (den_v == 1.0)).sum())
    # 2. Private to Block (fixed/near-fixed >= 80% in Block), ancestral in Denisovan (den_v == 0), rare_bg
    n_priv_B_fixed = int((rare_bg & (pB >= 0.80) & (den_v == 0.0)).sum())
    # 3. Private to Denisovan (den_v > 0, weighted by den_v: 0.5 het, 1.0 hom), ancestral in Block (pB < 0.05), rare_bg
    mask_priv_den = rare_bg & (pB < 0.05) & (den_v > 0.0)
    n_priv_den_weighted = float(den_v[mask_priv_den].sum())
    n_priv_den_hom = int((mask_priv_den & (den_v == 1.0)).sum())
    n_priv_den_het = int((mask_priv_den & (den_v == 0.5)).sum())
    n_priv_den_not_in_gnomad = int((mask_priv_den & (~in_g)).sum())
    # 4. Nesting test: polymorphic WITHIN Block (0.05 <= pB < 0.80), rare_bg
    poly_B = rare_bg & (pB >= 0.05) & (pB < 0.80)
    n_poly_B_ancDen = int((poly_B & (den_v == 0.0)).sum())
    n_poly_B_derDen = int((poly_B & (den_v > 0.0)).sum())
    # Also check looser background (< 0.10) for within-Block nesting
    poly_B_all = (pB >= 0.05) & (pB < 0.80) & (pA < 0.10)
    n_poly_B_all_ancDen = int((poly_B_all & (den_v == 0.0)).sum())
    n_poly_B_all_derDen = int((poly_B_all & (den_v > 0.0)).sum())

    # Bimodality check across ALL Pan-African haplotypes (distances to Block consensus)
    pan_idx = np.where(Dt.G["PanAfrican"])[0]
    # compute distance of every Pan-African hap to Block consensus at the gnomAD-variable sites in tract
    # (note: non-gnomAD sites are identical across all modern humans, so gnomAD sites capture 100% of modern human pairwise diffs!)
    cons_B = (pB >= 0.5).astype(np.float32)
    pan_dists = np.zeros(len(pan_idx), dtype=np.float32)
    for idx_s, off in enumerate(all_var_offs):
        if off not in poly_map: continue
        k, g_ref, g_alt = poly_map[off]
        ab = int(a_base[off]); rb = int(h_ref[off]) if int(h_ref[off]) > 0 else int(d_ref[off])
        if ab != rb and ab != g_alt: continue
        # Wait: find its index in B_rows? Easier: recompute directly from poly_map
    # Direct fast computation over gnomAD sites in B:
    g_sites = [(i, poly_map[off][0], int(a_base[off]) == poly_map[off][2]) for i, off in enumerate(all_var_offs) if off in poly_map and (int(a_base[off]) == poly_map[off][1] or int(a_base[off]) == poly_map[off][2])]
    # Actually map cleanly:
    g_idx_in_H = []; g_flip = []; g_cons = []
    bi = 0
    for off in all_var_offs:
        ab = int(a_base[off]); rb = int(h_ref[off]) if int(h_ref[off]) > 0 else int(d_ref[off])
        has_g = off in poly_map; has_d = int(d_gt[off]) > 0
        if has_g:
            k, g_ref, g_alt = poly_map[off]
            if has_d and int(d_alt[off]) != g_alt: continue
            alt_b = g_alt
        else:
            alt_b = int(d_alt[off])
        if ab != rb and ab != alt_b: continue
        if has_g:
            g_idx_in_H.append(k); g_flip.append(ab == alt_b); g_cons.append(cons_B[bi])
        bi += 1
    H_pan = H_hid[g_idx_in_H][:, pan_idx].astype(np.float32)
    for j, fl in enumerate(g_flip):
        if fl: H_pan[j] = 1.0 - H_pan[j]
    pan_d = np.abs(H_pan - np.array(g_cons, dtype=np.float32)[:, None]).sum(0)
    # Count Pan-African haps in bins: close to Block (< 0.35 * mean(B_A)), intermediate (0.35-0.65), far (> 0.65)
    lo_cut = 0.35 * diffs_B_A; hi_cut = 0.65 * diffs_B_A
    n_close = int((pan_d < lo_cut).sum())
    n_inter = int(((pan_d >= lo_cut) & (pan_d <= hi_cut)).sum())
    n_far = int((pan_d > hi_cut).sum())

    # Direction verdict heuristic
    if n_priv_B_fixed >= 2 * max(1, n_poly_B_derDen) and n_poly_B_derDen <= 2:
        topo = "Sister clade (Block monophyletic, Denisovan outside)"
    elif n_poly_B_derDen >= 3 and n_poly_B_derDen >= n_priv_B_fixed:
        topo = "Denisovan nests inside Block diversity"
    else:
        topo = "Tight/ambiguous (few private fixed diffs)"

    return dict(
        locus=nm, block_label=block_label, n_haps=int(nB), span_kb=round(L_span/1e3, 1),
        L_callable=L_eff, offset_frac=round(offset_frac, 4),
        diffs_BB=round(diffs_BB, 2), diffs_B_den=round(diffs_B_den, 2),
        diffs_B_den_range=[round(diffs_B_den_min, 1), round(diffs_B_den_max, 1)],
        diffs_B_A=round(diffs_B_A, 2), diffs_A_den=round(diffs_A_den, 2), diffs_AA=round(diffs_AA, 2),
        d_BB_per10kb=round(d_BB*1e4, 2), d_B_den_per10kb=round(d_B_den*1e4, 2),
        d_B_A_per10kb=round(d_B_A*1e4, 2), d_A_den_per10kb=round(d_A_den*1e4, 2),
        tmrca_B_ka=round(tmrca_B_ka, 1), tsplit_B_den_ka=round(tsplit_B_den_ka, 1),
        tsplit_B_den_lowmu_ka=round(tsplit_B_den_lowmu, 1),
        tsplit_A_den_ka=round(tsplit_A_den_ka, 1), t_AA_ka=round(t_AA_ka, 1), t_B_A_ka=round(t_B_A_ka, 1),
        rel_split_vs_ordAFR=round(rel_split, 3) if rel_split else None,
        derived_balance=dict(
            shared_Block_Den=n_shared_BD, shared_Block_Den_hom=n_shared_BD_hom,
            private_Block_fixed=n_priv_B_fixed,
            private_Den_weighted=round(n_priv_den_weighted, 1),
            private_Den_hom=n_priv_den_hom, private_Den_het=n_priv_den_het,
            private_Den_not_in_gnomad=n_priv_den_not_in_gnomad,
            poly_within_Block_ancInDen=n_poly_B_ancDen,
            poly_within_Block_derInDen=n_poly_B_derDen,
            poly_within_Block_all_ancInDen=n_poly_B_all_ancDen,
            poly_within_Block_all_derInDen=n_poly_B_all_derDen,
        ),
        bimodal_panAFR=dict(n_close=n_close, n_intermediate=n_inter, n_far=n_far, lo_cut=round(lo_cut,1), hi_cut=round(hi_cut,1)),
        topology_call=topo,
    ), (pan_d, per_hap_B_den, B, A, O, den_v, site_pos)

results = []
chr10D_detail = None

for t in targets:
    nm = t["name"]; ch = t["ch"]
    z = np.load(SL + nm + ".npz")
    pos = z["pos"]; ref = z["ref"]; alt = z["alt"]
    Hall = np.unpackbits(z["H"], axis=1)[:, :int(z["nhap"])]
    anc_z = np.load(Z4 + f"ancestral/{nm}.npz")
    den_z = np.load(Z4 + f"den_full/{nm}.npz")

    if nm == "chr10_D":
        pos19 = z["pos19"]
        # Use exact Stage Y block D membership (score >= 0.75 from hap_scores_chr10D.npz)
        hs = np.load("/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz", allow_pickle=True)
        sc = hs["score"][Dt.hid]
        mem_afr = np.where((sc >= 0.75) & Dt.AFRICANS)[0]
        nonm_afr = np.where((sc < 0.25) & Dt.AFRICANS)[0]
        nonm_ooa = np.where((sc < 0.25) & Dt.G["OutOfAfrica"])[0]
        H_hid = Hall[:, Dt.hid]
        res, extra = analyze_block(
            nm, ch, t["b38"], t["e38"], t["s19"], t["e19"],
            "African D (all African D)", mem_afr, nonm_afr, nonm_ooa,
            H_hid, pos, ref, alt, pos19, 64664651, 64698911, anc_z, den_z
        )
        results.append(res)
        chr10D_detail = (res, extra, mem_afr, nonm_afr, nonm_ooa, sc)
        # Save pan_d and per_hap_B_den for plotting
        np.savez_compressed(Z4 + "results/chr10D_dists.npz", pan_d=extra[0], b_den=extra[1])
    else:
        a = np.load(Y2 + f"archaic/{nm}.npz")
        pos19 = a["pos19"]
        det = Dt.detect(Hall, pos)
        H_hid = det["H"]; pos_hid = det["pos"]; si = det["site_index"]
        ref_hid = ref[si]; alt_hid = alt[si]; pos19_hid = pos19[si]
        # Find qualifying Denisovan-like blocks (from Stage Y2)
        y2_blks = {b["cluster"]: b for b in A_y2[nm]["blocks"]}
        chosen_clusters = []
        for c in Dt.qualifying(det):
            yb = y2_blks.get(c["cluster"])
            if not yb or not yb["verdict"].startswith("Denisovan-like (near"): continue
            if yb["metrics"]["diag_allele_shared"]["den"][1] < 25: continue
            # Pick best African-only/Africa-mostly and (if present) best Papuan/non-African
            chosen_clusters.append((c, yb))
        # Deduplicate: keep top African-only/shared-Africa-mostly and top non-African (Papuan)
        by_type = {}
        for c, yb in chosen_clusters:
            grp = "Papuan/non-AFR" if c["kind"] == "non-African" else "African-block"
            if grp not in by_type or yb["metrics"]["diag_allele_shared"]["den"][1] > by_type[grp][1]["metrics"]["diag_allele_shared"]["den"][1]:
                by_type[grp] = (c, yb)
        for grp, (c, yb) in by_type.items():
            mem = c["members"]
            nonm = np.setdiff1d(np.arange(H_hid.shape[1]), mem)
            nonm_afr = np.intersect1d(nonm, np.where(Dt.AFRICANS)[0])
            nonm_ooa = np.intersect1d(nonm, np.where(Dt.G["OutOfAfrica"])[0])
            tlo = c.get("tract_start", int(pos_hid.min()))
            thi = c.get("tract_end", int(pos_hid.max()))
            res, _ = analyze_block(
                nm, ch, t["b38"], t["e38"], t["s19"], t["e19"],
                f"{grp} ({c['kind']}, n={c['n']})", mem, nonm_afr, nonm_ooa,
                H_hid, pos_hid, ref_hid, alt_hid, pos19_hid, tlo, thi, anc_z, den_z
            )
            results.append(res)

json.dump(results, open(Z4 + "results/stageZ4_summary.json", "w"), indent=2)
print(f"{'Locus':13s} {'Type':22s} {'L_cal':>5s} {'TMRCA':>6s} {'T_B-Den':>7s} {'T_A-Den':>7s} {'Rel':>5s} | {'ShBD':>4s} {'PrB':>4s} {'PrDen':>5s} {'(noG)':>5s} | {'PolyA':>5s} {'PolyD':>5s} | {'Inter':>5s} | Verdict")
for r in results:
    db = r["derived_balance"]; bm = r["bimodal_panAFR"]
    print(f"{r['locus']:13s} {r['block_label'][:22]:22s} {r['L_callable']:5d} {r['tmrca_B_ka']:5.0f}k {r['tsplit_B_den_ka']:6.0f}k {r['tsplit_A_den_ka']:6.0f}k {r['rel_split_vs_ordAFR'] or 0:5.2f} | {db['shared_Block_Den']:4d} {db['private_Block_fixed']:4d} {db['private_Den_weighted']:5.1f} {db['private_Den_not_in_gnomad']:5d} | {db['poly_within_Block_ancInDen']:5d} {db['poly_within_Block_derInDen']:5d} | {bm['n_intermediate']:5d} | {r['topology_call']}")
