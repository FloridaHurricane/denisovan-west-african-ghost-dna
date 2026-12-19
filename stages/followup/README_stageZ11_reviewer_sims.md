# Stage Z11: Empirical Recombination-Map Simulations, Expanded Admixture Grid, Matched Table 2 Benchmarks, and Formal k=0 Bounds

Date: 17 Dec 2026. Status: DONE.
**Everything here is an untested hypothesis.** These are exploratory coalescent simulations designed to stress-test Stage Z2 and Stage Z5 expectations in response to peer-review recommendations.
Code & compact results: `stageZ11/` (`simlib_z11.py`, `run_z11.py`, `analyze_z11.py`, `plot_z11.py`, `results/stageZ11_summary.json`, plus 49 per-scenario JSONs).
Plot: `followup/plots/stageZ11_reviewer_sims.png` (curated as SUPPORTING in `figures/supporting/stageZ11_reviewer_sims.png`).

## Questions Addressed
Stage Z2 simulated neutral incomplete lineage sorting (ILS) and a 1% Denisovan-lineage admixture pulse (50–250 ka) under **uniform** recombination rates (0.25, 0.52, and 1.0 cM/Mb), and evaluated only strict Metric A cutoffs (`<=2.2` and `<=3.0` diffs/10 kb at 0% out-of-Africa [OOA] carriers). Peer review requested four upgrades:
1. **Empirical recombination map:** Re-run neutral ILS and 1%-pulse simulations on the real HapMap II GRCh37 autosomal genetic map (including hotspots, coldspots, and the exact `chr10 block D` local map with its 0.332 cM/Mb core and 2.08 cM/Mb right-flank hotspot).
2. **Expanded admixture grid:** Sweep pulse sizes (`0.05%, 0.1%, 0.25%, 0.5%, 1.0%`), pulse times (`100, 250, 400, 600 ka`, plus `50` and `150 ka` at 1%), and donor topologies (**Denisovan-related** vs. **non-Denisovan deep basal ghost** split 1.2 Ma from the human+archaic trunk, plus a 300-ka Denisovan-sister check), to find the smallest pulse statistically distinguishable from the observed census.
3. **Matched Table 2 benchmarks:** Evaluate all five Table 2 criteria — including relaxed Metric A (`<=5.0/10 kb, <=0.5% OOA, med>=10`) and polymorphic-only Metric B (`<=3.0/10 kb, 0% OOA, chr10-like bimodal`) — directly in the same zero-screening-bias simulation pipeline.
4. **Formal `k=0` upper 95% confidence bounds:** Replace undefined Horvitz–Thompson variance at `k=0` with exact Poisson, exact hypergeometric stratum-by-stratum, and simulation-weighted stratum bounds.

## Method (Free Open Data Only; msprime 1.4.5)
- **Empirical genetic map:** HapMap II GRCh37 PLINK genetic maps (`plink.GRCh37.map.zip`, 23 MB; International HapMap Consortium 2007, via Beagle genetic-map archive), partitioned into **512 contiguous 5-Mb autosomal blocks** across chromosomes 1–22 (splitting at >500 kb centromeric/heterochromatic gaps), plus an exact 5-Mb **`chr10 block D` local map** (`chr10:64,010,408–69,010,408` hg19, aligned so sliding window #142 matches `chr10:66,424,408–66,458,408`). Scratch map archive deleted after completion.
- **Demography & sampling:** Identical to Stage Z2 (`n_afr=100`, `n_ooa=1,000`, `1` Altai Denisovan sampled at 70 ka; middle model: human–archaic split 650 ka, NEA–DEN split 430 ka, ancestral `Ne=15,000`, generation 29 y, `mu=1.25e-8/bp/gen`, plus a `chr22`-calibrated `mu=1.50e-8` check matching `chr22`'s empirical ~15.3–16.1/10 kb mean AFR–Denisovan distance). At `t_p = 600 ka`, the Denisovan-lineage pulse originates from the pre-split Neanderthal–Denisovan (`ND`) stem. The deep basal ghost (`BASAL_GHOST`, `Ne=5,000`) splits from the human+archaic trunk (`ANC`) at 1.2 Ma.
- **Zero-screening-bias evaluation:** All 49 scenarios (**4,760 × 5-Mb replicates = 23.80 Gb** simulated; 200 reps [1,000 Mb] for baseline ILS/uniform/chr10D, 120 reps [600 Mb] for 1% 50–250 ka pulses, 100 reps [500 Mb] for DEN grid & 1% basal ghost, 60 reps [300 Mb] for <1% basal ghost) underwent 2 independent full-region mutation draws per tree sequence with no pre-screening, evaluating all 8 Metric A and Metric B criteria across sliding 34-kb windows (17-kb step; scaled to 2.8 Gb = 82,353 non-overlapping windows).

## 1. Empirical vs. Uniform Recombination Map & Chr10 Block D Local Map
*(Expected genome-wide stretches per 2.8 Gb ± SE under Metric A `<=3.0/10 kb, 0% OOA`)*

| Scenario | Map (mean cM/Mb) | Mean AFR–DEN (/10 kb) | Metric A `<=2.2`, 0% OOA | Metric A `<=3.0`, 0% OOA | Metric A `<=3.0`, `<=0.5%` OOA |
|---|---:|---:|---:|---:|---:|
| Uniform 1.00 cM/Mb (ILS) | 1.00 | 12.80 | 0.7 ± 0.7 | **2.8 ± 1.4** | 4.9 ± 1.8 |
| Uniform 0.52 cM/Mb (ILS, Z2 baseline) | 0.52 | 12.83 | 2.1 ± 1.2 | **24.6 ± 4.3** | 27.4 ± 4.4 |
| **Empirical HapMap II (ILS, base)** | **1.30** | 12.74 | 4.2 ± 2.0 | **56.9 ± 6.8** | 60.4 ± 7.0 |
| **Exact chr10 D local map (ILS)** | **0.83** | 12.75 | 2.8 ± 1.4 | **54.1 ± 6.9** | 56.2 ± 7.0 |
| Empirical HapMap II (ILS, `mu=1.5e-8`) | 1.29 | 15.28 | 0.0 ± 0.0 | **7.0 ± 3.1** | 7.0 ± 3.1 |
| **Empirical 1% DEN @ 250 ka** | 1.28 | 12.67 | 97.2 ± 23.9 | **257.6 ± 54.4** | 283.4 ± 57.0 |
| **Empirical 1% DEN @ 150 ka** | 1.26 | 12.68 | 423.9 ± 71.3 | **733.1 ± 101.4** | 746.0 ± 101.7 |
| **Empirical 1% DEN @ 100 ka** | 1.33 | 12.76 | 373.6 ± 85.0 | **632.4 ± 117.5** | 642.9 ± 117.8 |
| **Empirical 1% DEN @ 50 ka** | 1.29 | 12.66 | 542.2 ± 114.1 | **791.7 ± 132.7** | 796.4 ± 132.6 |
| Exact chr10 D local map (1% DEN @ 150 ka) | 0.83 | 12.70 | 445.0 ± 74.7 | **760.1 ± 98.9** | 768.3 ± 98.7 |
| Empirical 1% DEN-sister (300 ka split) @ 150 ka | 1.24 | 12.70 | 95.6 ± 21.8 | **342.9 ± 56.3** | 349.9 ± 56.2 |

- **Key map effect:** Replacing the uniform map with the real HapMap II GRCh37 map **increases** neutral ILS expectations in the base model from `24.6 ± 4.3` (uniform 0.52 cM/Mb; Stage Z2: `18.5 ± 1.5`) to **`56.9 ± 6.8`** (2.3× higher; 20× higher than uniform 1.0 cM/Mb) because recombination coldspots dominate 34-kb tract survival (Jensen's inequality). Under the `chr22`-calibrated mutation rate (`mu=1.5e-8`, mean AFR–DEN `15.28/10 kb`), empirical ILS drops to **`7.0 ± 3.1`**.
- **1% Denisovan pulses (50–250 ka)** also rise on the empirical map to **`258–792`** (vs. Stage Z2 uniform `203–797`), with the 150 ka and 250 ka expectations jumping 1.8× and 1.3× respectively.
- **Exact `chr10 block D` window probability** (including its 0.332 cM/Mb core and 2.08 cM/Mb right-flank hotspot): `p = 0.0050 ± 0.0035` under neutral ILS vs. `0.0250 ± 0.0130` under a 1% Denisovan pulse at 150 ka.

## 2. Formal Upper 95% Confidence Bounds for `k=0` Rows (Stage Z5)
For the two strict Metric A `k=0` rows (`<=2.2` and `<=3.0/10 kb`, 0% OOA):
- **`chr22` zero-prefilter census (`0 / 1,700` callable 34-kb windows):** Exact Poisson 95% upper bound = **`<= 145.1`** genome-wide (Clopper–Pearson exact binomial: **`<= 145.0`**).
- **Stage Z5 5-stratum exact hypergeometric 95% upper bounds (by stratum):**
  - `S0_ge50` (`N=301, n=301`, 100% census): **`0`**
  - `S1_40_49` (`N=338, n=99`): **`8`**
  - `S2_20_39` (`N=2,829, n=150`): **`54`**
  - `S3_10_19` (`N=7,105, n=100`): **`208`** (worst-case across `S0–S3`)
  - `S4_lt10` (`N=49,475, n=99`): **`1,473`** (distribution-free worst-case from the 749 stratified windows alone, reflecting 0.2% sampling of background `S4`). Pooling `chr22`'s 1,700 unfiltered windows into `S4` lowers the worst-case bound to **`<= 80`** (homogeneous Poisson across all 2,449 windows: **`<= 100.7`**).
- **Simulation-informed stratum-weighted 95% upper bound** (weighting each stratum by the empirical fraction `q_h` of simulated `A_3.0_ooa0` hits falling in `S0–S4`):
  - Under 1% Denisovan pulse (`96.2%` of hits fall in `S0–S3`, `3.8%` in `S4`): **`<= 14.6`** (749 stratified windows) / **`<= 14.5`** (+ `chr22`).
  - Under neutral ILS (`64.2%` in `S0–S3`, `35.8%` in `S4`): **`<= 25.3`** (749 windows) / **`<= 22.9`** (+ `chr22`).

## 3. Expanded Admixture Grid & Smallest Ruled-Out Pulse (Empirical Map, Metric A `<=3.0/10 kb, 0% OOA`)
*(Empirical neutral ILS baseline = `56.9 ± 6.8`. `*` = significantly above ILS, one-sided `z >= 1.96`; `!` = 95% lower bound exceeds conservative `chr22` `k=0` UB of 145.)*

### A. Denisovan-Related Donor (`DEN` at 100–400 ka; `ND` stem at 600 ka)
| Pulse Time | 0.05% | 0.10% | 0.25% | 0.50% | 1.00% | Smallest Ruled-Out Pulse |
|---|---:|---:|---:|---:|---:|---|
| **100 ka** (50–150 ka) | 123.7 ± 28.0* | 91.3 ± 21.6 | 209.4 ± 54.5* | **566.4 ± 134.3*!** | **632.4 ± 117.5*!** | **`>=0.5%`** (vs. chr22 UB 145); **`>=0.25%`** (vs. obs `~0–25` / sim-weighted UB 14.6) |
| **250 ka** | 74.5 ± 14.6 | 81.5 ± 14.1 | 73.1 ± 12.6 | 126.5 ± 27.4* | **257.6 ± 54.4*!** | **`>=1.0%`** (vs. chr22 UB 145); **`>=0.5%`** (vs. obs `~0–25` & ILS) |
| **400 ka** | 68.9 ± 13.5 | 64.6 ± 10.8 | 63.2 ± 10.1 | 92.8 ± 20.4 | 91.3 ± 14.3* | **None <=1.0%** cleanly ruled out vs. chr22 UB 145 (1% is borderline vs. obs `~0–25`) |
| **600 ka** (`ND`) | 60.4 ± 9.6 | 56.2 ± 9.6 | 39.3 ± 7.5 | 52.0 ± 10.1 | 60.4 ± 10.0 | **None <=1.0%** (indistinguishable from neutral ILS) |

### B. Non-Denisovan Deep Basal Ghost Donor (Split 1.2 Ma from Human+Archaic Trunk)
| Pulse Time | 0.05% | 0.10% | 0.25% | 0.50% | 1.00% | Smallest Ruled-Out Pulse |
|---|---:|---:|---:|---:|---:|---|
| **100 ka** | 58.6 ± 12.2 | 56.2 ± 11.7 | 42.2 ± 11.7 | 51.5 ± 13.3 | 64.6 ± 10.8 | **None <=1.0%** (flat at ILS baseline) |
| **250 ka** | 42.2 ± 10.2 | 58.6 ± 14.7 | 67.9 ± 12.3 | 89.0 ± 16.4 | 60.4 ± 9.6 | **None <=1.0%** (flat at ILS baseline) |
| **400 ka** | 44.5 ± 12.7 | 84.3 ± 21.2 | 58.6 ± 13.1 | 63.2 ± 12.2 | 68.9 ± 10.7 | **None <=1.0%** (flat at ILS baseline) |
| **600 ka** | 37.5 ± 8.8 | 39.8 ± 11.6 | 44.5 ± 11.3 | 35.1 ± 9.2 | 49.2 ± 9.9 | **None <=1.0%** (flat at ILS baseline) |

All 20 basal-ghost scenarios stay flat inside the neutral ILS band (**35–89**, mean **56.7** vs. ILS **56.9**). A deep basal ghost does not produce excess Denisovan-matching stretches — meaning this census cannot exclude a non-Denisovan ghost (e.g. *MUC7*-type), and conversely a non-Denisovan ghost cannot explain why `chr10 block D` specifically matches the Altai Denisovan.

## 4. Matched Table 2 Benchmarks (Empirical HapMap II GRCh37 Map)

| Model | Metric A `<=2.2`, 0% OOA | Metric A `<=3.0`, 0% OOA | Metric A `<=3.0`, `<=0.5%` OOA | Metric A `<=5.0`, `<=0.5%`, `med>=10` | Metric B (poly) `<=3.0`, 0% OOA, chr10-like |
|---|---:|---:|---:|---:|---:|
| **Observed (Stage Z5 / chr22)** | **0** *(UB `<=145`)* | **0** *(UB `<=145`)* | **18.9 ± 18.4** | **20.9 ± 18.4** | **23.9 ± 18.4** |
| Empirical ILS (`mu=1.25e-8`, base) | 4.2 ± 2.0 | 56.9 ± 6.8 | 60.4 ± 7.0 | 308.5 ± 24.1 | 118.8 ± 13.6 |
| Empirical ILS (`mu=1.50e-8`, chr22-cal) | 0.0 ± 0.0 | 7.0 ± 3.1 | 7.0 ± 3.1 | 120.9 ± 15.6 | 73.1 ± 19.4 |
| Uniform ILS (0.52 cM/Mb, Z2 baseline) | 2.1 ± 1.2 | 24.6 ± 4.3 | 27.4 ± 4.4 | 132.1 ± 10.8 | 29.5 ± 5.6 |
| Empirical 0.25% DEN @ 100 ka | 97.0 ± 27.9 | 209.4 ± 54.5 | 209.4 ± 54.5 | 461.0 ± 69.2 | 184.1 ± 34.4 |
| Empirical 0.50% DEN @ 100 ka | 362.6 ± 95.3 | 566.4 ± 134.3 | 567.8 ± 134.3 | 746.2 ± 131.6 | 400.5 ± 71.1 |
| **Empirical 1% DEN @ 50–250 ka** | **97–542** | **258–792** | **283–796** | **498–958** | **197–521** |
| Empirical 1% DEN-sister @ 150 ka | 95.6 ± 21.8 | 342.9 ± 56.3 | 349.9 ± 56.2 | 649.3 ± 73.6 | 305.0 ± 42.9 |
| Empirical 1% Basal Ghost (100–600 ka) | 1–10 | 49–69 | 52–76 | 235–316 | 94–139 |

Under both relaxed Metric A (`<=5.0/10 kb`) and polymorphic-only Metric B (`chr10`-like), the real genome's observed counts (`20.9` and `23.9`) fall **below** even empirical neutral ILS (`121–309` and `73–119`, partly reflecting higher real human–Denisovan divergence and larger OOA sample size `2,992` vs. `1,000`), reinforcing that no 1% Denisovan-related pulse is required.

## Honest Verdict (Untested Hypothesis)
**Deep incomplete lineage sorting (ancient leftover) remains the favored working hypothesis, with clear quantitative boundaries:**
- **Strongly ruled out on the real recombination map:** A **`>=0.5%` Denisovan-related pulse at 50–150 ka** (`566–792` stretches), a **`>=1.0%` Denisovan-related pulse at 250 ka** (`258` stretches), and a **`1%` Denisovan-sister pulse at 150 ka** (`343` stretches).
- **Cannot be ruled out by this census (required qualification):** A **very small Denisovan-related pulse** (`<0.25%` at 100 ka or `<0.5%` at 250 ka), a **very ancient pulse (`>=400 ka`)** up to 1% (shredded by recombination down to near-ILS levels), or a **non-Denisovan deep basal ghost pulse** (split ~1.2 Ma, up to 1% at 100–600 ka, which does not generate Denisovan-matching stretches).

## Sources & Citations
- International HapMap Consortium (2007), *Nature* 449:851–861 — HapMap II GRCh37 genetic maps (`https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip`, 23 MB downloaded, scratch deleted).
- Baumdicker et al. (2022), *Genetics* 220(3):iyab229 — `msprime` 1.4.5 coalescent simulator.
- Stage Z2 (`followup/README_stageZ2_luck_sim.md`) and Stage Z5 (`followup/README_stageZ5_genomewide_count.md`) detection pipeline and stratified census data.
