import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import zipfile
import numpy as np
import msprime

WIN = 34000
HALF = 17000
AFR_FREQ = 0.10
ALTAI_AGE = 70000
GENOME_BP = 2.8e9
NWIN_GENOME = GENOME_BP / WIN  # 82,352.94 non-overlapping 34-kb windows (matches Stage Z2)

METRICS = [
    "A_2.2_ooa0",          # Metric A: <=2.2/10kb, 0% OOA (Stage Z2 tight)
    "A_3.0_ooa0",          # Metric A: <=3.0/10kb, 0% OOA (Stage Z2 exact)
    "A_3.0_ooa05",         # Metric A: <=3.0/10kb, <=0.5% OOA (Table 2 row 3)
    "A_5.0_ooa0",          # Metric A: <=5.0/10kb, 0% OOA (Stage Z5 relaxed)
    "A_5.0_ooa05_div10",   # Metric A: <=5.0/10kb, <=0.5% OOA, med_afr>=10 (Table 2 row 4)
    "B_2.2_ooa0",          # Metric B (poly-only): <=2.2/10kb, 0% OOA (Stage Z5)
    "B_3.0_ooa0",          # Metric B (poly-only): <=3.0/10kb, 0% OOA (Stage Z5)
    "B_3.0_ooa0_chr10",    # Metric B: <=3.0/10kb, 0% OOA, med_afr>=10, bimodal gap<=2.27% (Table 2 row 5)
]

STRATA_NAMES = ["S0_ge50", "S1_40_49", "S2_20_39", "S3_10_19", "S4_lt10"]


def load_hapmap_blocks(map_zip, block_len=5_000_000, max_gap=500_000):
    """Load HapMap II GRCh37 PLINK genetic maps for autosomes 1..22 and extract contiguous block_len RateMaps."""
    blocks = []
    chr10_d_block = None
    with zipfile.ZipFile(map_zip) as zf:
        names = zf.namelist()
        for ch in range(1, 23):
            target = [n for n in names if f"chr{ch}." in n and n.endswith(".map")]
            if not target:
                continue
            pos = []
            cm = []
            with zf.open(target[0]) as f:
                for line in f:
                    parts = line.decode("utf-8").split()
                    if len(parts) >= 4:
                        cm.append(float(parts[2]))
                        pos.append(int(parts[3]))
            pos = np.array(pos, dtype=np.int64)
            cm = np.array(cm, dtype=np.float64)
            # Ensure strictly increasing pos and non-decreasing cm
            keep = np.concatenate(([True], np.diff(pos) > 0))
            pos = pos[keep]
            cm = np.maximum.accumulate(cm[keep])

            # Split into contiguous segments separated by gaps > max_gap
            gaps = np.where(np.diff(pos) > max_gap)[0]
            seg_starts = np.concatenate(([0], gaps + 1))
            seg_ends = np.concatenate((gaps + 1, [len(pos)]))

            for s_idx, e_idx in zip(seg_starts, seg_ends):
                p_seg = pos[s_idx:e_idx]
                c_seg = cm[s_idx:e_idx]
                if len(p_seg) < 10 or (p_seg[-1] - p_seg[0]) < block_len:
                    continue
                cur = int(p_seg[0])
                end_limit = int(p_seg[-1])
                while cur + block_len <= end_limit:
                    blocks.append((ch, cur, cur + block_len, p_seg, c_seg))
                    cur += block_len

            if ch == 10:
                # 5-Mb window centered on chr10 block D (hg19 chr10:66,424,408-66,458,668)
                d_s = 64_000_000
                d_e = d_s + block_len
                chr10_d_block = (10, d_s, d_e, pos, cm)

    return blocks, chr10_d_block


def make_ratemap(p_seg, c_seg, start, end):
    """Build an msprime.RateMap on [0, end - start] from (pos, cm) arrays."""
    L = float(end - start)
    # Find markers strictly inside (start, end)
    i0 = int(np.searchsorted(p_seg, start, side="right"))
    i1 = int(np.searchsorted(p_seg, end, side="left"))
    inner_p = p_seg[i0:i1]
    inner_c = c_seg[i0:i1]

    c_start = float(np.interp(start, p_seg, c_seg))
    c_end = float(np.interp(end, p_seg, c_seg))

    bp = np.concatenate(([0.0], (inner_p - start).astype(np.float64), [L]))
    cm_vals = np.concatenate(([c_start], inner_c, [c_end]))
    cm_vals = np.maximum.accumulate(cm_vals)

    # Collapse zero-length bp intervals if any
    keep = np.concatenate(([True], np.diff(bp) > 0))
    bp = bp[keep]
    cm_vals = cm_vals[keep]

    rates = np.diff(cm_vals) * 0.01 / np.diff(bp)
    rates = np.maximum(rates, 0.0)
    mean_cm_mb = (cm_vals[-1] - cm_vals[0]) / (L / 1e6)
    return msprime.RateMap(position=bp, rate=rates), float(mean_cm_mb)


def build_demography(P):
    """Build msprime.Demography matching Stage Z2, extended with basal ghost and ancient ND pulses."""
    g = P["gen"]
    G = lambda y: y / g
    N = P["Ne"]
    d = msprime.Demography()
    d.add_population(name="AFR", initial_size=N)
    t_g = G(25000)
    d.add_population(name="OOA", initial_size=20000, growth_rate=np.log(10) / t_g)
    d.add_population(name="NEA", initial_size=3000)
    d.add_population(name="DEN", initial_size=5000)
    d.add_population(name="ND", initial_size=5000)
    d.add_population(name="ANC", initial_size=N)

    donor = P.get("donor", "NONE")  # "NONE", "DEN", "BASAL_GHOST", "DEN_SISTER"
    if donor == "BASAL_GHOST":
        d.add_population(name="BG", initial_size=P.get("ghost_Ne", 5000))
        d.add_population(name="SUPER_ANC", initial_size=N)
    elif donor == "DEN_SISTER":
        d.add_population(name="GH", initial_size=5000)
        d.add_population(name="DEN2", initial_size=5000)

    d.add_population_parameters_change(time=t_g, initial_size=2000, growth_rate=0, population="OOA")
    d.add_mass_migration(time=G(P.get("ooa", 60000)), source="OOA", dest="AFR", proportion=1.0)

    if P.get("pulse") and donor != "NONE":
        f, tp = P["pulse"]
        if donor == "DEN":
            # Before 430 ka (ND split), DEN and NEA are separate; at tp >= nd, pulse comes from ND stem
            dest_pop = "DEN" if tp < P["nd"] else "ND"
            d.add_mass_migration(time=G(tp), source="AFR", dest=dest_pop, proportion=f)
        elif donor == "BASAL_GHOST":
            d.add_mass_migration(time=G(tp), source="AFR", dest="BG", proportion=f)
        elif donor == "DEN_SISTER":
            d.add_mass_migration(time=G(tp), source="AFR", dest="GH", proportion=f)

    if donor == "DEN_SISTER":
        d.add_population_split(time=G(P.get("ghost_split", 300000)), derived=["GH", "DEN"], ancestral="DEN2")
        d.add_population_split(time=G(P["nd"]), derived=["NEA", "DEN2"], ancestral="ND")
    else:
        d.add_population_split(time=G(P["nd"]), derived=["NEA", "DEN"], ancestral="ND")

    d.add_population_split(time=G(P["split"]), derived=["AFR", "ND"], ancestral="ANC")

    if donor == "BASAL_GHOST":
        d.add_population_split(
            time=G(P.get("basal_split", 1_200_000)), derived=["ANC", "BG"], ancestral="SUPER_ANC"
        )

    d.sort_events()
    return d


def eval_ts_mutations(ts, P, seed_base, n_mut_draws=3, target_half_idx=None):
    """Simulate mutations across full ts with ZERO screening bias and evaluate all 8 Table 2 metrics."""
    nA = P["n_afr"]
    nO = P["n_ooa"]
    nH = nA + nO
    den = nH
    mu = P["mu"]
    L = int(ts.sequence_length)
    n_half = L // HALF
    n_win = n_half - 1  # sliding 34-kb windows with 17-kb step

    metric_hits = np.zeros(len(METRICS), dtype=np.float64)
    afr_only_hits = 0.0
    mean_afr_rate_sum = 0.0
    strata_A30 = np.zeros(len(STRATA_NAMES), dtype=np.float64)
    strata_all = np.zeros(len(STRATA_NAMES), dtype=np.float64)
    target_hits = np.zeros(len(METRICS), dtype=np.float64) if target_half_idx is not None else None

    for r in range(n_mut_draws):
        tm = msprime.sim_mutations(ts, rate=mu, random_seed=int(seed_base + r + 1))
        half_A = np.zeros((n_half, nH), dtype=np.int32)
        half_B = np.zeros((n_half, nH), dtype=np.int32)
        half_s = np.zeros(n_half, dtype=np.int32)

        for var in tm.variants():
            b = int(var.site.position) // HALF
            if b >= n_half:
                continue
            g = var.genotypes
            gh = g[:nH]
            d = g[den]
            diff = gh != d
            half_A[b] += diff
            # Polymorphic in modern humans?
            g0 = gh[0]
            if np.any(gh != g0):
                half_B[b] += diff
                # Count Africa-private SNVs (AFR >= 10%, OOA == 0% for either allele)
                # Fast path for biallelic (almost all sites):
                ooa_alt = int(np.count_nonzero(gh[nA:]))
                if ooa_alt == 0:
                    if int(np.count_nonzero(gh[:nA])) >= 10:
                        half_s[b] += 1
                elif ooa_alt == nO:
                    if int(np.count_nonzero(gh[:nA] == 0)) >= 10:
                        half_s[b] += 1

        # Combine adjacent 17-kb halves into 34-kb sliding windows
        mA = half_A[:-1] + half_A[1:]  # (n_win, nH)
        mB = half_B[:-1] + half_B[1:]  # (n_win, nH)
        snv_priv = half_s[:-1] + half_s[1:]  # (n_win,)

        rA_afr = mA[:, :nA] / 3.4
        rA_ooa = mA[:, nA:] / 3.4
        rB_afr = mB[:, :nA] / 3.4
        rB_ooa = mB[:, nA:] / 3.4

        mean_afr_rate_sum += float(rA_afr.mean())

        # Vectorized evaluation across all n_win windows
        a_22_afr = (rA_afr <= 2.2).mean(axis=1) >= AFR_FREQ
        a_22_ooa0 = (rA_ooa <= 2.2).sum(axis=1) == 0

        a_30_afr = (rA_afr <= 3.0).mean(axis=1) >= AFR_FREQ
        a_30_ooa0 = (rA_ooa <= 3.0).sum(axis=1) == 0
        a_30_ooa05 = (rA_ooa <= 3.0).mean(axis=1) <= 0.005

        a_50_afr = (rA_afr <= 5.0).mean(axis=1) >= AFR_FREQ
        a_50_ooa0 = (rA_ooa <= 5.0).sum(axis=1) == 0
        a_50_ooa05 = (rA_ooa <= 5.0).mean(axis=1) <= 0.005
        a_med10 = np.median(rA_afr, axis=1) >= 10.0

        b_22_afr = (rB_afr <= 2.2).mean(axis=1) >= AFR_FREQ
        b_22_ooa0 = (rB_ooa <= 2.2).sum(axis=1) == 0

        b_30_afr = (rB_afr <= 3.0).mean(axis=1) >= AFR_FREQ
        b_30_ooa0 = (rB_ooa <= 3.0).sum(axis=1) == 0
        b_med10 = np.median(rB_afr, axis=1) >= 10.0
        b_bimod = ((rB_afr > 3.0) & (rB_afr < 6.0)).mean(axis=1) <= (30.0 / 1322.0)

        masks = [
            a_22_afr & a_22_ooa0,
            a_30_afr & a_30_ooa0,
            a_30_afr & a_30_ooa05,
            a_50_afr & a_50_ooa0,
            a_50_afr & a_50_ooa05 & a_med10,
            b_22_afr & b_22_ooa0,
            b_30_afr & b_30_ooa0,
            b_30_afr & b_30_ooa0 & b_med10 & b_bimod,
        ]
        for mi, m in enumerate(masks):
            metric_hits[mi] += float(m.mean())
            if target_half_idx is not None:
                target_hits[mi] += float(m[target_half_idx])

        afr_only_hits += float(a_30_afr.mean())

        # Record stratum distribution of windows and of A_3.0_ooa0 hits
        s_bins = [
            snv_priv >= 50,
            (snv_priv >= 40) & (snv_priv <= 49),
            (snv_priv >= 20) & (snv_priv <= 39),
            (snv_priv >= 10) & (snv_priv <= 19),
            snv_priv < 10,
        ]
        hit_a30 = masks[1]
        for si, sb in enumerate(s_bins):
            strata_all[si] += float(sb.sum())
            strata_A30[si] += float((sb & hit_a30).sum())

    res = dict(
        p_win=(metric_hits / n_mut_draws).tolist(),
        p_afr_only=float(afr_only_hits / n_mut_draws),
        mean_afr_rate=float(mean_afr_rate_sum / n_mut_draws),
        strata_A30=(strata_A30 / n_mut_draws).tolist(),
        strata_all=(strata_all / n_mut_draws).tolist(),
    )
    if target_hits is not None:
        res["target_p"] = (target_hits / n_mut_draws).tolist()
    return res
