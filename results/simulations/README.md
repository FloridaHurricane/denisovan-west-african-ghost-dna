# results/simulations/

**Untested hypothesis work.** Compact simulation summaries. Large per-replicate simulation outputs (30-80 MB each) are not stored.

| File | Contents |
|---|---|
| `sim_summary.json`, `mut_summary.json` | Follow-up 2: structured-ancestry and ghost-group simulations for chr10 block D, and local ape-divergence check |
| `sim_summary3.json`, `part4_summary.json` | Follow-up 3: extreme-tail tests, low-recombination reruns |
| `summary5_final_rescore.json` | Follow-up 5 (part 6): finer recombination maps, catalog-metric fix, gene conversion |
| `gc_sensitivity_summary.json` | Gene-conversion comparison, pyrho YRI map: Ragsdale 2023 merger with no, quarter (1.5e-8), half (3.0e-8) and full (5.9e-8) gene conversion, and Cousins 2025 with no and full gene conversion (Runs 1-3, 18 Dec 2026) |
| `run1_cousins_fullGC_summary.json` | **Run 1 (18 Dec 2026):** Cousins et al. 2025 model (1.5 Ma split) + full gene conversion (5.9e-8) on the pyrho YRI map, 600 replicates. Extreme stretches (score >= 34.15) per genome: 375.6 without gene conversion, 71.5 with full gene conversion (81% drop), real African baseline 530.7. Extreme Denisovan-looking stretches: 11.3 to 0.0. |

**Status:** Runs 2 and 3 are done and included in `gc_sensitivity_summary.json`. The ghost-model comparison is in [../path1_gc_showdown/](../path1_gc_showdown/). Gene-conversion rates are msprime initiation rates per bp per generation; 5.9e-8 with 100 bp tracts equals ~5.9e-6 per-site involvement.
