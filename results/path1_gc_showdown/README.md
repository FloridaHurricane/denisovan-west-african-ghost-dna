# Path 1 (Super-Archaic Ghost) vs. Path 2 (African Stem) Under Short-Patch DNA-Copying (Gene Conversion)

**Status:** Untested hypothesis work. Free local Python simulation only (0 MB downloaded, zero paid APIs/models).

## Purpose
In `followup6`, realistic short-patch DNA-copying (gene conversion; tract length `100 bp`) caused published ~1.5 Ma African Stem models (**Path 2**: Ragsdale et al. 2023 and Cousins et al. 2025) to collapse on ultra-deep (`d_blk_ord >= 34.15` per 10 kb) Africa-only Denisovan-looking stretches — dropping from `10.74–11.26` per genome at No GC down to `0.00–0.22` at Full GC (`5.9e-8`), versus **12** (**8** at 10–15% frequency) in the real verified 1000G African catalog.

This head-to-head showdown puts **Path 1 (a ~2.75 Ma Super-Archaic Ghost population)** through the **exact same** `followup6` scoring pipeline (`pyrho_yri` recombination map, `design.json` 5-Mb segments, archaic jointly callable mask + 1000G strict mask, `simrule` 5–30% African frequency, catalog metric, `1.25e-8` mutation rate, `1,322` AFR + `2,992` OOA + `1` Altai Denisovan + `3` Neanderthal haplotypes) across all four gene-conversion levels:
- **No GC:** `0`
- **Quarter GC:** `1.5e-8` (100 bp tract)
- **Half GC:** `3.0e-8` (100 bp tract)
- **Full GC:** `5.9e-8` (100 bp tract)

Each GC level simulated **120 stratified 5-Mb replicates** (`600 Mb` = `35,160` overlapping 34-kb windows per GC level; `2.4 Gb` total across the 4 runs) with identical per-replicate seeds (`9000 + 41 * i`), using `NW=3` workers (`1,760.4 s` = `29.3 min` total wall time).

## Path 1 Model & Published Parameter Sources
Built directly on the Stage Z11 backbone (`catalog/followup/check2_ratio_sim.py` and `catalog/followup5/sim_followup4_base.py`):
- **Ghost split time:** `2.75 Ma` from the human–Neanderthal–Denisovan ancestor (`ANC`), matching our 34-stretch median ape-calibrated age (`2.76 Ma`) and within the super-archaic divergence range in Hubisz et al. (2020, *PLoS Genetics*).
- **Ghost -> early modern Africans pulse:** `5%` at `127 ka`, within Durvasula & Sankararaman (2020, *Science Advances*) `2–19%` range and matching our 34-stretch median length-based mixing age (`~127 ka`).
- **Ghost -> Denisovan pulse:** `5%` at `350 ka`, matching Prüfer et al. (2014, *Nature*) and Hubisz et al. (2020, *PLoS Genetics*) `~3–6%` super-archaic contribution into Altai Denisovan (`~300–400 ka`).
- **Ghost effective population size:** `N_e = 5,000`; generation time `29 yr`; mutation rate `1.25e-8`.
- **Recombination map:** `pyrho_yri` (Spence & Song 2019, *Science Advances*, GRCh38).
- **Path 2 comparisons:** Ragsdale et al. (2023, *Nature*) and Cousins, Scally & Durbin (2025, *Nature Genetics*), read directly from `followup6/results/gc_sensitivity_summary.json`.

## Head-to-Head Results (Per 2.8 Gb Genome, Stratum-Reweighted ± 1 SE)

| Model & GC Level | Ultra-Deep Denisovan-Looking (`>=34.15`) | At Block D's 10–15% Freq (`f1015`) | Ultra-Deep All Types (`>=34.15`) | Deep (`>=28.0`) Den-Looking | Max `dbo10` (Africa-only) | Median Unbroken Tract (Length-Age) |
|---|---:|---:|---:|---:|---:|---:|
| **Real Verified 1000G African Catalog** | **12** | **8** | **93** *(530.7 dense)* | — | ~45+ | **59.8 kb** (`~127 ka`) |
| **Path 1 Ghost (2.75 Ma) — No GC** | **104.53 ± 22.25** | **36.51 ± 12.58** | 2,314.4 ± 115.5 | 260.7 ± 36.3 | 63.1 | 155.0 kb (`~59 ka`, n=23) |
| **Path 1 Ghost (2.75 Ma) — Quarter GC** | **169.46 ± 32.46** | **41.00 ± 14.40** | 2,452.3 ± 153.5 | 359.5 ± 48.0 | 64.7 | 119.7 kb (`~65 ka`, n=37) |
| **Path 1 Ghost (2.75 Ma) — Half GC** | **98.64 ± 25.32** | **28.09 ± 13.21** | 1,992.1 ± 127.7 | 253.2 ± 37.8 | 64.1 | 132.7 kb (`~64 ka`, n=21) |
| **Path 1 Ghost (2.75 Ma) — Full GC** | **89.87 ± 20.46** | **33.02 ± 13.69** | 1,848.4 ± 108.8 | 287.1 ± 41.0 | 61.1 | 163.2 kb (`~52 ka`, n=19) |
| *Path 2 Ragsdale 2023 — No GC* | *10.74 ± 4.20* | *2.01 ± 1.80* | *61.2* | — | *49.3* | — |
| *Path 2 Ragsdale 2023 — Quarter GC* | *4.18 ± 2.66* | *2.01 ± 1.80* | *25.0* | — | *45.2* | — |
| *Path 2 Ragsdale 2023 — Half GC* | *0.67 ± 0.39* | *0.22 ± 0.22* | *18.9* | — | *39.6* | — |
| *Path 2 Ragsdale 2023 — Full GC* | *0.22 ± 0.22* | *0.00 ± 0.00* | *4.3* | — | *37.2* | — |
| *Path 2 Cousins 2025 — No GC* | *11.26 ± 4.15* | *4.25 ± 2.54* | *375.6* | — | *71.4* | — |
| *Path 2 Cousins 2025 — Full GC* | *0.00 ± 0.00* | *0.00 ± 0.00* | *71.5* | — | *46.1* | — |

## Key Findings & Honest Caveats
1. **Path 1 cleanly survives Full and Half short-patch DNA-copying where Path 2 collapsed:** Going from No GC to Full GC reduces Path 1 ultra-deep Denisovan-looking stretches by only **14%** (`104.5 -> 89.9`; and `36.5 -> 33.0` at 10–15% frequency), whereas Path 2 drops by **98–100%** (`10.74 -> 0.22` in Ragsdale 2023; `11.26 -> 0.00` in Cousins 2025).
2. **Caveat 1 — A 5% ghost pulse *overshoots* the real catalog:** At Full GC, `5%` AFR / `5%` DEN produces ~7x more ultra-deep Denisovan-looking stretches (`89.9` vs. `12`) and ~3.5x more total ultra-deep stretches (`1,848` vs. `530.7` dense baseline). That implies a **smaller ghost pulse (~1–2% into Africans)** would match the real catalog's exact counts even under Full GC.
3. **Caveat 2 — Simulated unbroken tracts at `127 ka` are ~2x longer than the real 34 stretches:** Conditioning on ultra-deep 34-kb windows favors surviving long tracts (length-biased ascertainment), giving simulated medians of `120–163 kb` (`pyrho_yri` length-age `~52–65 ka`) versus the real 34 stretches' median of `59.8 kb` (`~127 ka`). Under Path 1, matching an ascertained median of `~60 kb` would point to an **older mixing window (~200–300 ka)** rather than `127 ka`.

## Files
- `run_path1_showdown.py`: 120-rep msprime simulation + exact `followup6` evaluation + per-SNP unbroken tract length measurement.
- `summarize_and_plot.py`: Stratum-reweighted summary (`summarize5.py` + strict mask) and head-to-head chart generator.
- `path1_vs_path2_summary.json`: Complete machine-readable summary for all 4 Path 1 GC levels, Path 2 (`followup6`), and real 1000G catalog.
- `path1_vs_path2_gc_showdown.png`: Publication-style head-to-head comparison chart.
- `results/rescore_pyrho_yri_{nogc,gcquarter,gchalf,gcfull}_path1_120.json`: Full per-replicate window outputs.
## Follow-up: Quarter-GC bump diagnosis and tuned Path 1 confirmation (untested hypothesis)

### Quarter-GC bump (104.5 -> 169.5)
Not tract splitting. Windows per counted Denisovan-looking stretch stayed the same (1.57 no GC vs 1.60 quarter GC), and hit windows rose along with clusters (36 -> 59 windows; 23 -> 37 clusters). Paired by replicate, the difference is 0.117 clusters per replicate, SE 0.072, t = 1.62 (not significant; 23 replicates higher, 17 lower, 80 equal). Replicate 113 went from 0 to 4 clusters; excluding it leaves 105.9 vs 154.5. Half and full GC fall back to 98.6 and 89.9. Diagnosis: sampling noise on a rare count.

### Tuned Path 1 (ghost 2.75 Ma, 1.5% into Africans at 250 ka, 5% into Denisovans at 350 ka, full GC 5.9e-8)
Same pipeline, 120 stratified 5-Mb replicates, seeds 9000+41*i, NW=3. Runtime 1,035.9 s (100 bp tract) and 950.8 s (300 bp tract). 0 MB downloaded.

| Target | Real | Tuned, 100 bp tract | Tuned, 300 bp tract |
|---|---:|---:|---:|
| Ultra-deep Denisovan-looking per genome | 12 | 12.36 ± 6.91 | 4.96 ± 4.96 |
| Same, at 10-15% African frequency | 8 | 0.00 | 4.96 ± 4.96 |
| Ultra-deep, all types | 93 verified / 530.7 dense | 294.8 ± 43.1 | 90.3 ± 20.4 |
| Neither : Both (deep) | 8.93 | 5.30 | 16.05 |
| Median unbroken length, Denisovan-looking | 59.8 kb (~127 ka) | 152.5 kb (n=3 clusters; length-age 102 ka) | 135.8 kb (n=1) |
| Median unbroken length, all ultra-deep types | — | 139.0 kb (n=64) | 135.8 kb (n=19) |

Raw Denisovan-looking ultra-deep hit windows: 100 bp tract, 5 windows in 3 clusters (African frequencies 5.7%, 15.6%, 25.6-29.7%); 300 bp tract, 2 windows in 1 cluster (14.6%). The 100 bp run's 15.6% cluster sits just outside the 10-15% band, which is why that band count is 0.

Verdict: the tuned model matches the real count of 12 ultra-deep Denisovan-looking stretches at a 100 bp tract (12.4), but it does not match all four targets at once. The 10-15% frequency count, the unbroken lengths (~2.3-2.5x longer than 59.8 kb), and the Neither:Both ratio all miss, and the 300 bp tract drops the Denisovan-looking count to 5.0. Counts rest on only 1-3 simulated stretches, so the uncertainties are large.
