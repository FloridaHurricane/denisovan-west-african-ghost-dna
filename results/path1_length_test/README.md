# Path 1 stretch-length test: earlier ghost mixing times (18 Dec 2026)

**Status:** Untested hypothesis work for paper v3.5 (Section 3.16, Table 4, Figure 17). Free local Python only; nothing downloaded.

## Question
The tuned ~2.75 Ma ghost model (African pulse 1.5% at 250 ka, full gene conversion: initiation rate 5.9e-8/bp/gen, 100 bp tracts) matches the real count of ultra-deep Denisovan-looking stretches, but its simulated unbroken stretches are about twice as long as the real catalog (median ~125-139 kb vs ~60 kb). Does moving the ghost pulse into Africans earlier shorten them?

## Method
Same Path 1 simulator and followup6 scoring pipeline as the tuned confirmation (`results/path1_gc_showdown/`), local pyrho YRI maps, same seeds (9000 + 41*i). Each earlier-mixing condition used the first 36 of the 120 paired 5-Mb segments. Conditions: 350 ka at 1.5% and 3%; 450 ka at 1.5%, 3% and 5%; 550 ka at 1.5%.

## Files
- `summary.tsv`, `summary.json`: counts per genome and unbroken-length summaries for every condition.
- `path1_length_test.png`: lengths (top) and ultra-deep counts (bottom).
- `scripts/`: simulator, scoring helper, summarizers and run scripts. The per-condition result JSON files (~1.2 MB each) stay on the working computer.

## Result (summary.tsv)
| Condition | Ultra-deep Denisovan-looking per genome | All-types tracts (n; median kb) |
|---|---:|---:|
| Real catalog | 12 | 34 Denisovan-looking: 59.8; 134 mystery: 60.3 |
| 250 ka, 1.5% (first 36) | 13.60 ± 13.60 | 16; 125.2 |
| 250 ka, 1.5% (all 120) | 12.36 ± 6.91 | 64; 139.0 |
| 350 ka, 1.5% | 0.00 | 9; 109.8 |
| 350 ka, 3% | 13.56 ± 13.56 (one tract, 154.9 kb) | 13; 106.8 |
| 450 ka, 1.5% | 0.00 | 4; 177.2 |
| 450 ka, 3% | 0.00 | 5; 76.4 |
| 450 ka, 5% | 0.00 | 18; 98.6 |
| 550 ka, 1.5% | 0.00 | 3; 117.9 |

Earlier pulses shorten simulated stretches only partway, and ultra-deep Denisovan-looking stretches disappear in five of the six earlier-mixing conditions. Simulated 250 ka tracts sit in slower-recombining intervals (median 0.19 cM/Mb Denisovan-looking, 0.27 cM/Mb all types) than real catalog stretches (0.407 and 0.411 cM/Mb), which explains part but not all of the gap. A planned constant-rate run at 0.411 cM/Mb failed to start and was not rerun. The ~2x length gap remains an open challenge for single-pulse ghost models.
