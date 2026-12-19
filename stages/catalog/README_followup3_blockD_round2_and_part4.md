# Follow-up 3: round 2 of the chr10 block D extreme-tail tests, plus part 4 (low recombination) — untested hypotheses

chr10 block D (hg19 chr10:66,424,408–66,458,668) is a 34.3-kb stretch found almost only in Africans. It matches Denisovans (it is DNA that looks Denisovan, older than the Denisovans themselves) and differs from ordinary African copies by 34.15 differences per 10 kb. Everything here is an **untested hypothesis**, uses open data and simulations only, and was run in Python. No AI Studio or paid models were used. Same setup, metrics and filters as follow-up 2: real sample sizes, 5-Mb runs, 34-kb sliding windows, the same callability and type rules.

"Denisovan-type" / "Denisovan-looking" = windows classed Den or DenLean. Counts of stretches are *clusters* (overlapping 34-kb windows merged). Per-genome counts are clusters scaled to 2.8 Gb.

**Real catalog, for comparison:** 34 verified Denisovan-only, 20 Neanderthal-only, 134 verified "neither", 15 both. At ≥34.15 per 10 kb: 12 Denisovan-only, 4 Neanderthal-only, 70 neither, 7 both. Of the Denisovan-only ones at ≥34.15, 8 are at 10–15% frequency.

## Round 2 (0.68 cM/Mb)

| Model | runs | Highest Africa-only divergence | Highest Denisovan-looking Africa-only | Africa-only ≥34.15 (clusters) | of which Denisovan-looking (windows) | Denisovan-looking ≥34.15 at 10–15% (windows) | Per genome, deep ≥20: Den / Nea / neither / both | Per genome, ≥34.15 all types | Per genome, ≥34.15: Den / Nea / neither / both |
|---|---|---|---|---|---|---|---|---|---|
| Plain shared ancestry (baseline) | 150 | 31.12 | 31.12 | 0 | 0 | 0 | 100.8 / 63.5 / 3.7 / 313.6 | 0.0 | 0.0 / 0.0 / 0.0 / 0.0 |
| Ghost to Africa: split 2 Ma, 5% at 200 ka (follow-up 2) | 150 | 37.17 | 35.58 | 14 | 2 | 0 | 556.3 / 574.9 / 250.1 / 5667.2 | 52.3 | 7.5 / 3.7 / 0.0 / 41.1 |
| Cousins et al. 2025 (follow-up 2, 150 runs) | 150 | 34.34 | 30.96 | 1 | 0 | 0 | 339.7 / 410.7 / 306.1 / 5547.7 | 3.7 | 0.0 / 0.0 / 0.0 / 3.7 |
| Ghost to both: split 2 Ma, 5% to Denisovan 350 ka, 2% to Africa 150 ka | 150 | 39.70 | 38.95 | 17 | 3 | 0 | 526.4 / 317.3 / 67.2 / 3449.6 | 63.5 | 7.5 / 7.5 / 0.0 / 52.3 |
| Ghost to both: split 3 Ma, 10% to Denisovan 350 ka, 1% to Africa 150 ka | 150 | 50.92 | 42.88 | 158 | 50 | 16 | 522.7 / 347.2 / 85.9 / 2288.5 | 589.9 | 130.7 / 7.5 / 29.9 / 462.9 |
| Ghost to both: split 4 Ma, 20% to Denisovan 350 ka, 0.5% to Africa 150 ka | 150 | 57.77 | 51.12 | 255 | 190 | 45 | 545.1 / 462.9 / 112.0 / 1444.8 | 952.0 | 369.6 / 48.5 / 89.6 / 720.5 |
| Ghost to both: split 1.5 Ma, 5% to Denisovan 300 ka, 3% to Africa 250 ka | 150 | 33.48 | 28.33 | 0 | 0 | 0 | 250.1 / 242.7 / 70.9 / 1765.9 | 0.0 | 0.0 / 0.0 / 0.0 / 0.0 |
| Ghost to Africa: split 2 Ma, 0.1% at 200 ka | 150 | 32.85 | 26.18 | 0 | 0 | 0 | 93.3 / 104.5 / 3.7 / 489.1 | 0.0 | 0.0 / 0.0 / 0.0 / 0.0 |
| Ghost to Africa: split 2 Ma, 0.25% at 200 ka | 150 | 38.21 | 31.60 | 3 | 0 | 0 | 123.2 / 119.5 / 18.7 / 761.6 | 11.2 | 0.0 / 3.7 / 3.7 / 3.7 |
| Ghost to Africa: split 2 Ma, 0.5% at 200 ka | 150 | 35.35 | 26.92 | 1 | 0 | 0 | 149.3 / 156.8 / 18.7 / 1030.4 | 3.7 | 0.0 / 0.0 / 0.0 / 3.7 |
| Ghost to Africa: split 4 Ma, 0.1% at 200 ka | 150 | 54.04 | 43.38 | 36 | 1 | 0 | 108.3 / 126.9 / 33.6 / 586.1 | 134.4 | 3.7 / 3.7 / 18.7 / 119.5 |
| Ghost to Africa: split 4 Ma, 0.25% at 200 ka | 150 | 51.92 | 40.25 | 68 | 5 | 1 | 130.7 / 119.5 / 33.6 / 854.9 | 253.9 | 14.9 / 11.2 / 22.4 / 235.2 |
| Ghost to Africa: split 4 Ma, 0.5% at 200 ka | 150 | 54.80 | 45.26 | 155 | 12 | 3 | 242.7 / 164.3 / 138.1 / 1400.0 | 578.7 | 41.1 / 37.3 / 78.4 / 545.1 |
| Cousins et al. 2025 (3× rerun, 450 runs) | 450 | 36.08 | 33.00 | 5 | 0 | 0 | 309.9 / 388.3 / 318.6 / 5424.5 | 6.2 | 0.0 / 0.0 / 1.2 / 5.0 |
| **Real catalog** | | 34.15 (block D) | | | | | 34 / 20 / 134 / 15 | | 12 / 4 / 70 / 7 |

Chart: results/followup3_round2.png.

**Round 2 in plain words:**
- **Ghost group mixing into both the Denisovan line and Africans:** yes, it can make Denisovan-looking Africa-only stretches as divergent as block D. The split-3-Ma and split-4-Ma versions produced them, including some at 10–15% frequency. But they also produce far too many deep stretches of every kind: about 520 Denisovan-looking deep stretches per genome versus 34 real, and 130–370 Denisovan-looking ones at ≥34.15 versus 12 real. The split-1.5-Ma version makes none at block D's level.
- **Low-mixing scan (one ghost into Africa):** the 2-Ma settings at 0.1–0.5% keep counts low but never make a Denisovan-looking stretch at block D's level. The 4-Ma settings do reach block D's level, but almost all of their deep stretches look like both archaics ("both"), and the Denisovan-looking ones at ≥34.15 are few (1–12 windows in 750 Mb). The closest to the real counts is split 4 Ma, 0.1%: deep counts 108 / 127 / 34 versus real 34 / 20 / 134, but 134 stretches per genome at ≥34.15, mostly "both", and only 3.7 Denisovan-looking ones per genome at ≥34.15.
- **Cousins 2025, 3× rerun (450 runs, 2.25 Gb):** highest Africa-only divergence 36.08, but the highest Denisovan-looking one is 33.00. No Denisovan-looking Africa-only stretch reached 34.15 in 2.25 Gb. The 5 clusters at ≥34.15 were 4 "both" and 1 "neither".
- **Best fit in round 2:** none fits block D and the genome-wide counts together. The ghost-to-both model with a 3-Ma split is the best at *producing* block-D-like stretches, and was taken as the best ghost model for part 4. The 4-Ma, 0.1% ghost-to-Africa model is closest on the deep counts but rarely makes Denisovan-looking block-D-level stretches.

## Part 4: low recombination (reviewer critique)

The reviewer pointed out that earlier runs used 0.68 cM/Mb while block D sits at about 0 cM/Mb, and that 750 Mb is too small to judge a top-4 genome-wide outlier. We reran four models at **0.05 cM/Mb** and at **0 cM/Mb** (no recombination at all), **600 runs × 5 Mb = 3 Gb per model per rate** (the full target was reached). The models: Ragsdale 2023 merger with stem migration, Ragsdale 2023 continuous migration, Cousins et al. 2025, and the best ghost model from round 2 (ghost to both, split 3 Ma). The 0.68 rows are the earlier runs, for comparison.

| Model | cM/Mb | Mb simulated | Highest Africa-only divergence | Highest Denisovan-looking Africa-only | Africa-only ≥34.15 (clusters) | Denisovan-looking ≥34.15 (windows) | Denisovan-looking ≥34.15 at 10–15% (windows) | Per genome, deep ≥20: Den / Nea / neither / both | Per genome, ≥34.15 all types | Per genome, ≥34.15: Den / Nea / neither / both | Per genome, Den ≥34.15 at 10–15% |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ragsdale 2023 merger with stem migration | 0.68 | 750 | 27.70 | 23.83 | 0 | 0 | 0 | 123.2 / 63.5 / 14.9 / 1198.4 | 0.0 | 0.0 / 0.0 / 0.0 / 0.0 | 0.0 |
| Ragsdale 2023 merger with stem migration | 0.05 | 3000 | 51.59 | 48.11 | 237 | 56 | 15 | 814.8 / 851.2 / 177.3 / 5008.3 | 221.2 | 31.7 / 18.7 / 17.7 / 162.4 | 7.5 |
| Ragsdale 2023 merger with stem migration | 0 | 3000 | 51.20 | 43.88 | 291 | 242 | 0 | 364.0 / 488.1 / 118.5 / 2828.0 | 271.6 | 69.1 / 6.5 / 34.5 / 167.1 | 0.0 |
| Ragsdale 2023 continuous migration | 0.68 | 750 | 22.40 | 22.40 | 0 | 0 | 0 | 3.7 / 0.0 / 0.0 / 3.7 | 0.0 | 0.0 / 0.0 / 0.0 / 0.0 | 0.0 |
| Ragsdale 2023 continuous migration | 0.05 | 3000 | 39.92 | 31.67 | 4 | 0 | 0 | 100.8 / 124.1 / 38.3 / 644.9 | 3.7 | 0.0 / 0.9 / 0.9 / 2.8 | 0.0 |
| Ragsdale 2023 continuous migration | 0 | 3000 | 37.73 | 36.46 | 6 | 2 | 0 | 65.3 / 14.0 / 10.3 / 438.7 | 5.6 | 1.9 / 0.0 / 0.0 / 5.6 | 0.0 |
| Cousins et al. 2025 | 0.68 | 2250 | 36.08 | 33.00 | 5 | 0 | 0 | 309.9 / 388.3 / 318.6 / 5424.5 | 6.2 | 0.0 / 0.0 / 1.2 / 5.0 | 0.0 |
| Cousins et al. 2025 | 0.05 | 3000 | 82.02 | 63.36 | 946 | 107 | 22 | 738.3 / 848.4 / 579.6 / 5692.4 | 882.9 | 75.6 / 81.2 / 204.4 / 660.8 | 18.7 |
| Cousins et al. 2025 | 0 | 3000 | 106.13 | 50.15 | 381 | 177 | 134 | 460.1 / 510.5 / 168.0 / 2758.0 | 355.6 | 72.8 / 91.5 / 108.3 / 326.7 | 39.2 |
| Ghost to both, split 3 Ma | 0.68 | 750 | 50.92 | 42.88 | 158 | 50 | 16 | 522.7 / 347.2 / 85.9 / 2288.5 | 589.9 | 130.7 / 7.5 / 29.9 / 462.9 | 44.8 |
| Ghost to both, split 3 Ma | 0.05 | 3000 | 75.50 | 65.65 | 1079 | 410 | 114 | 855.9 / 1091.1 / 353.7 / 2960.5 | 1007.1 | 197.9 / 148.4 / 158.7 / 784.0 | 60.7 |
| Ghost to both, split 3 Ma | 0 | 3000 | 59.71 | 51.59 | 653 | 199 | 10 | 414.4 / 525.5 / 144.7 / 1252.5 | 609.5 | 58.8 / 80.3 / 63.5 / 484.4 | 9.3 |
| **Real catalog** | | | 34.15 (block D) | | | | | 34 / 20 / 134 / 15 | | 12 / 4 / 70 / 7 | 8 |

Chart: results/part4_low_recombination.png. Machine-readable: results/part4_summary.json.

**Part 4 in plain words:**
- **The reviewer's point is right about reaching block D's level.** At low recombination, stretches stay unbroken for longer, so old lineages survive as long, very different pieces. The Ragsdale merger model, which never reached 34.15 at 0.68 cM/Mb (maximum 27.7), now reaches 51. It produces Denisovan-looking Africa-only stretches at ≥34.15: 31.7 per genome at 0.05 cM/Mb and 69 at 0 cM/Mb, against 12 real. Cousins 2025, which produced none at 0.68, now produces about 73–76 per genome.
- **But the same models now make far too many deep stretches overall.** Per genome, the Ragsdale merger model at 0.05 cM/Mb predicts about 815 Denisovan-looking, 851 Neanderthal-looking and 177 "neither" deep stretches, against 34 / 20 / 134 real, and about 221 stretches of any type at ≥34.15. Cousins 2025 at 0.05 predicts about 883 at ≥34.15 and 205 "neither". The ghost-to-both model stays far too high as well.
- **Ragsdale continuous migration** is the only model whose counts stay near or below the real ones at low recombination, but it almost never makes a block-D-level Denisovan-looking stretch: 0 at 0.05 cM/Mb, and 2 windows (1.9 per genome) at 0 cM/Mb.
- **Best fit:** no model fits block D and the genome-wide counts together, even at low recombination. Low recombination removes the earlier objection that structured models could not reach block D's divergence, but it does so by making many more very deep stretches of every kind than the catalog has.

Caveats: 0 cM/Mb means each 5-Mb run is one non-recombining block, so windows inside a run are strongly correlated; merging overlapping windows into clusters reduces but does not remove this. The simulated low-recombination regions are not matched to the real genome's coldspot layout, so per-genome scaling assumes the whole genome behaves like the simulated rate.

## Block D age under different calibrations

Age = 34.15 differences per 10 kb × 0.10 Ma, divided by the local mutation-rate ratio (Ensembl EPO ape divergence in block D over the 60-window baseline, from follow-up 2).

| Calibration | Block D local rate vs baseline | Block D age |
|---|---|---|
| Uncalibrated | 1.00 (assumed) | **3.42 Ma** |
| Chimp-calibrated (catalog value) | human–chimp 0.755 | **4.52 Ma** |
| Gorilla-calibrated | human–gorilla 1.00 | **3.41 Ma** |
| Orangutan-calibrated (extra) | human–orangutan 1.08 | 3.17 Ma |

The reviewer is right that chimp calibration makes the age older. Block D's human–chimp divergence is low (0.75), but its human–gorilla (1.00) and chimp–gorilla (0.98) divergence are at the baseline, so the low human–chimp value does not look like a lower local mutation rate. The gorilla-calibrated and uncalibrated ages agree at about 3.4 Ma, so **block D is most likely about 3.4 million years old, not 4.5**. This is still far older than the roughly 0.6–0.8 Ma human–Denisovan split. Details: results/blockD_ages_calibration.json.

## Sources (open data)
- Ragsdale AP, Weaver TD, Atkinson EG, Hoal EG, Möller M, Henn BM, Gravel S. A weakly structured stem for human origins in Africa. Nature 617:755–763 (2023). Demes models from the Supplementary Data.
- Cousins T, Scally A, Durbin R. A structured coalescent model reveals deep ancestral structure shared by all modern humans. Nature Genetics 57:856–864 (2025).
- Ensembl EPO primate alignments, via the Ensembl REST API (local ape divergence, follow-up 2).
- deCODE genetic map (block D recombination rate, reviewer critique).
- 1000 Genomes Project Consortium, Nature 2015 (sample sizes).
- msprime: Baumdicker et al. 2022. Demes: Gower et al. 2022.

## Downloads
New downloads for this stage: **0 MB**. All runs reuse the follow-up 2 models and setup. Scratch was not kept.

## Files
- sim_followup3.py: simulations (round 2 models; optional recombination argument for part 4).
- summarize3.py, plot_round2.py: round 2 summary and chart.
- summarize_part4.py: part 4 summary and chart.
- results/: raw simulation outputs and summaries.
