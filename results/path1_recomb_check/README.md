# Path 1 recombination-rate check at a fixed 0.411 cM/Mb (19 Dec 2026)

**Status:** Untested hypothesis work for paper v3.6 (Section 3.17, Table 5, Figure 19). Free local Python simulation only; nothing downloaded.

## Question
Section 3.16 found that simulated 250 ka tracts sit in slower-recombining intervals (median 0.19-0.27 cM/Mb) than real catalog stretches (~0.41 cM/Mb). Does locking recombination to the real catalog median (0.411 cM/Mb) close the ~2x unbroken-length gap, and/or produce Denisovan-looking stretches in the 10-15% frequency band?

## Method
Same msprime Path 1 simulator and scoring as `results/path1_gc_showdown/` and `results/path1_length_test/`: ghost split 2.75 Ma, 5% into Denisovans at 350 ka, African pulse at 250 ka, full gene conversion (initiation rate 5.9e-8/bp/gen, 100 bp tracts), mutation rate 1.25e-8, same 120 paired 5-Mb segments and seeds 9000+41*i, same masks and scoring. Only change: recombination fixed at 4.11e-9 per bp. Conditions: 1.5% and 3% pulses into Africans, 120 replicates each.

## Files
- `summary.json`, `summary.tsv`: counts per genome and unbroken-length summaries.
- `path1_recomb_check.png`: Figure 19.
- `scripts/`: simulator, scoring helper, summarizer and output writer. The per-condition result JSON files (~4 MB each) stay on the working computer.

## Result
| Condition | Ultra-deep Denisovan-looking per genome | At 10-15% | Ultra-deep, all types | Denisovan-looking median kb (n) | All-types median kb (n) |
|---|---:|---:|---:|---:|---:|
| Real catalog | 12 | 8 | 93 verified | 59.8 (34) | 60.3 (134 mystery) |
| 250 ka, 1.5%, variable map (baseline) | 12.36 +/- 6.91 | 0.00 | 294.8 +/- 43.1 | 152.5 (3) | 139.0 (64) |
| 250 ka, 1.5%, fixed 0.411 cM/Mb | 13.20 +/- 7.58 | 4.12 +/- 4.12 | 206.8 +/- 32.9 | 120.7 (3) | 114.8 (45) |
| 250 ka, 3%, fixed 0.411 cM/Mb | 32.57 +/- 12.11 | 9.26 +/- 6.59 | 489.3 +/- 52.0 | 113.9 (7) | 99.8 (106) |

The fixed real rate shortens simulated stretches by ~17-21% at 1.5% and populates the 10-15% band, but leaves them ~1.7-2.0x longer than the real ~60 kb. The 3% run matches the 10-15% band but overshoots the count ~2.7x.
