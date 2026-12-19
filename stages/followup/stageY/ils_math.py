# Stage Y part 3 (UNTESTED-HYPOTHESIS WORK): recombination-survival and incomplete-lineage-sorting (ILS) arithmetic for a 34-kb "ancient leftover" tract.
# Closed forms (transparent) + a small coalescent simulation for the genome-wide count. All assumptions are printed and saved.
import json, numpy as np, math
Y = "/workspace/ghost-dna/followup/stageY/"
r_loc = 0.52e-8          # per bp per generation: 0.52 cM/Mb at chr10:66.44 Mb hg19 (deCODE sex-averaged, 1-Mb bins; Stage R: 0.516)
r_avg = 1.2e-8           # genome-average sensitivity (about 1.2 cM/Mb)
ell = 34261              # bp; observed tract chr10:66,424,408-66,458,668 (hg19)
G = 2.8e9; GEN = 29.0
out = dict(assumptions=dict(r_local_per_bp_gen=r_loc, r_genome_avg_per_bp_gen=r_avg, tract_bp=ell, genome_bp=G, generation_years=GEN, note="Constant-size panmictic populations, Kingman coalescent, no gene flow, no selection, all recombination breaks a tract; mutation rate not needed."))
# ---- A. closed forms
rows = []
for Tg in (20000, 25000, 30000):
    for r, rn in ((r_loc, "0.52 cM/Mb"), (r_avg, "1.2 cM/Mb")):
        lam1 = r * Tg; lam2 = 2 * r * Tg      # one lineage down t generations: rate r*t per bp per side; two lineages meeting at T (pair IBD): 2*r*T per bp per side
        p_nobreak_one = math.exp(-r * ell * Tg)                      # no recombination in the 34-kb stretch along ONE lineage for t gens
        p_pair = (1 + lam2 * ell) * math.exp(-lam2 * ell)            # tract containing a focal point (left+right extents, each Exp(2rT)) is >= 34 kb
        rows.append(dict(T_gen=Tg, T_ka=Tg * GEN / 1000, recomb=rn, mean_side_kb_one_lineage=1 / lam1 / 1e3, mean_total_kb_one_lineage=2 / lam1 / 1e3, P_34kb_intact_one_lineage=p_nobreak_one, mean_side_kb_pair=1 / lam2 / 1e3, mean_total_kb_pair=2 / lam2 / 1e3, P_tract_ge34kb_pair=p_pair, pair_tracts_genome=G * lam2, pair_tracts_ge34kb_genome=G * lam2 * math.exp(-lam2 * ell)))
out["closed_forms"] = rows
# age implied if the observed 34 kb were the MEAN tract (rough, ignores the huge spread)
out["implied_age_if_34kb_is_mean_total_length"] = dict(one_lineage_introgression_gen=2 / (r_loc * ell), one_lineage_ka=2 / (r_loc * ell) * GEN / 1000, pair_IBD_gen=1 / (r_loc * ell), pair_IBD_ka=1 / (r_loc * ell) * GEN / 1000)
# ---- B. coalescent simulation: tree ((D,Den),(ordinary humans,Neanderthal)) under standard ILS
rng = np.random.default_rng(11)
def sim(S_hnd, tau, Nh, Na, nh=40, reps=60000):
    """humans: nh lineages, size Nh (diploid) back to S_hnd generations. Neanderthal+Denisovan: separate lineages until S_nd=S_hnd-tau, then ancestral pop size Na with the human lineages joining at S_hnd. Pattern: Den's first partner is a human clade X (not Nean); Nean's first partner is a disjoint human clade; 4<=|X|<=8 of 40 (10-20% like D)."""
    hits = 0; T1s = []; k_at_S = []
    for _ in range(reps):
        lin = [1 << i for i in range(nh)]; t = 0.0
        while len(lin) > 1:                                             # human coalescence until S_hnd
            k = len(lin); dt = rng.exponential(2 * Nh / (k * (k - 1) / 2))
            if t + dt > S_hnd: break
            t += dt; i, j = rng.choice(k, 2, replace=False); a, b = lin[i], lin[j]; lin = [x for q, x in enumerate(lin) if q not in (i, j)] + [a | b]
        k_at_S.append(len(lin))
        if len(lin) < 2: continue
        DEN, NEA = 1 << nh, 1 << (nh + 1)
        # Nean and Den in ancestral ND population from S_nd to S_hnd: coalesce at rate 1/(2Na) per gen
        t_nd_coal = rng.exponential(2 * Na)
        if t_nd_coal < tau: continue                                  # Nean and Den coalesced first (normal species-tree topology)
        t = S_hnd; items = lin + [DEN, NEA]; first = {}                # all lineages in HND ancestral pop
        while len(items) > 1:
            k = len(items); dt = rng.exponential(2 * Na / (k * (k - 1) / 2)); t += dt; i, j = rng.choice(k, 2, replace=False); a, b = items[i], items[j]
            for x, y in ((a, b), (b, a)):
                if x in (DEN, NEA) and x not in first: first[x] = (y, t)
            items = [x for q, x in enumerate(items) if q not in (i, j)] + [a | b]
            if DEN in first and NEA in first: break
        if DEN not in first or NEA not in first: continue
        (pd, td), (pn, tn) = first[DEN], first[NEA]
        if pd in (DEN, NEA) or pn in (DEN, NEA) or (pd & pn) or (pd & (DEN | NEA)) or (pn & (DEN | NEA)): continue          # both partners must be pure human clades and different
        x = bin(pd).count("1")
        if 4 <= x <= 8: hits += 1; T1s.append(td)
    return hits / reps, np.array(T1s), float(np.mean(np.array(k_at_S) >= 2))
sims = []
for S_hnd in (20000, 25000, 30000):
    for (Nh, Na) in ((10000, 10000), (15000, 15000)):
        tau = 9000; p, T1, pdeep = sim(S_hnd, tau, Nh, Na)
        row = dict(S_hnd_gen=S_hnd, S_ka=S_hnd * GEN / 1000, tau_gen=tau, N_human=Nh, N_ancestral=Na, P_deep_human_split=pdeep, P_pattern_per_locus=p, n_hits=int(len(T1)), mean_T1_gen=float(T1.mean()) if len(T1) else None)
        for r, rn in ((r_loc, "0.52"), (r_avg, "1.2")):
            if len(T1):
                lam = 2 * r * T1; row["tracts_genome_%s" % rn] = float(G * p * np.mean(lam)); row["tracts_ge34kb_genome_%s" % rn] = float(G * p * np.mean(lam * np.exp(-lam * ell))); row["P_ge34kb_given_pattern_%s" % rn] = float(np.mean((1 + lam * ell) * np.exp(-lam * ell)))
        sims.append(row); print(row)
out["ILS_simulation"] = sims
json.dump(out, open(Y + "results/stageY_ils_math.json", "w"), indent=1)
for x in rows: print(x)
print(out["implied_age_if_34kb_is_mean_total_length"])
