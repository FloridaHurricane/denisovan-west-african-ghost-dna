# Follow-up 5 (part 6): finer real recombination maps, matched masks, the type-metric fix, and gene conversion, for chr10 block D. Untested hypotheses

chr10 block D (hg19 chr10:66,424,408-66,458,668; hg38 chr10:64,664,651-64,698,911) is a 34.3-kb stretch found almost only in Africans. It is **Denisovan-looking DNA** (DNA that matches Denisovans, and appears older than the Denisovans themselves) and differs from ordinary African copies by 34.15 differences per 10 kb. Everything here is an **untested hypothesis**, uses open data and simulations only, and was run in Python on the shared computer.

## Why part 6

Follow-up 3 (part 4) ran the models at uniform low recombination (0.05 and 0 cM/Mb), because the deCODE 2010 map put block D at 0.0 cM/Mb. Part 6 asks the same question with finer, real recombination maps placed on real genome segments, with the simulated windows passed through the same quality masks as the real catalog.

## Corrections and checks that came out of this round

- **Block D age:** about **3.41 Ma** with gorilla calibration (3.42 Ma uncalibrated). The earlier catalog value of about 4.5 Ma (4.52) used chimp calibration, which is inflated: block D's human-chimp divergence is low (0.75 of baseline), but its human-gorilla (1.00) and chimp-gorilla (0.98) divergence are at the baseline, so the low human-chimp value does not look like a slower local mutation rate. See [follow-up 3](../followup3/README.md).
- **Block D is below average for recombination, not a true coldspot.** Rate across block D (34-kb windows): deCODE 2010 **0.0 cM/Mb**; deCODE 2019 **0.0979 cM/Mb** (about the 31st genome percentile); pyrho YRI **0.1818 cM/Mb** (about the 28th percentile). Genome medians are 0.31, 0.35 and 0.42 cM/Mb. So the 0 cM/Mb runs in part 4 were more extreme than block D's real setting. Details: results/results_mapstats.json.
- **Type-metric bug in the simulations.** The simulation code measured how close a window is to the archaic genomes with `(Ab != den).mean(0).sum()`: it averaged over haplotypes first, then summed over sites, which gives a sum of mismatch fractions. The catalog uses the mean over haplotypes of the number of differences, per 10 kb of callable bases: `.sum(0).mean() * 10000 / callable_bp`. With the old metric every simulation had more deep "both" stretches than "neither" stretches, the opposite of real data. Re-scoring all runs with the catalog metric removed this flip in all 7 runs: the deep neither/both ratio went from 0.012-0.086 (old) to **2.87-7.31** (fixed), in the same direction as real data (8.9 verified catalog, 15.1 Tier-1). Depth values and total counts did not change. The fix is in rescore_catalogmetric.py.

## Setup

- Maps: deCODE 2019 sex-averaged map (Halldorsson et al. 2019, UCSC hg38) and the pyrho YRI map (Spence & Song 2019). Same sampled real 5-Mb segments and stratum reweighting as part 5 (deCODE 2010 real-map design).
- 600 replicates x 5 Mb = **3 Gb per model per map**. Models: Ragsdale 2023 merger with stem migration, Ragsdale 2023 continuous migration, Cousins et al. 2025 structured model. One extra run: Ragsdale 2023 merger on pyrho YRI **with gene conversion** (5.9e-8 per bp, mean tract 100 bp).
- Masking: each simulated window is evaluated with the real archaic jointly callable mask (Denisova and Vindija FilterBed masks, MPI-EVA, lifted hg19 to hg38) at its real position, plus the 1000 Genomes strict mask; windows with fewer than 12,000 callable bases are skipped; distances are per 10 kb of callable bases, as in the catalog.
- Block rule 5-30% (same as the earlier simulations). "Deep" = dbo10 >= 20; "extreme" = dbo10 >= 34.15 (block D's level). Per-genome counts are scaled to 2.8 Gb.

## Results: 7 runs, fixed catalog metric, masked

| Model (map) | Deep per genome, all types | Deep: Den / Nea / neither / both | neither/both, fixed (old metric) | >=34.15 per genome, all types | >=34.15: Den / Nea / neither / both | Den >=34.15 at 10-15% | Max Africa-only dbo10 | Window dbo10 p50 / p99 |
|---|---|---|---|---|---|---|---|---|
| **Real, verified catalog** | 203 | 34 / 20 / 134 / 15 | 8.9 | 93 | 12 / 4 / 70 / 7 | 8 | 34.15 (block D) | |
| **Real, Tier-1 34-kb windows (like-for-like)** | 312 | 40 / 30 / 227 / 15 | 15.1 | 92 | 16 / 9 / 62 / 5 | 11 | | 13.34 / 31.34 (random windows) |
| Ragsdale 2023 continuous (deCODE 2019) | 525 | 42 / 34 / 355 / 124 | 2.872 (0.049) | 2.07 | 0.00 / 0.00 / 2.07 / 0.00 | 0.00 | 38.1 | 11.33 / 21.61 |
| Ragsdale 2023 continuous (pyrho YRI) | 400 | 29 / 26 / 276 / 85 | 3.242 (0.037) | 4.03 | 0.00 / 0.00 / 3.58 / 0.45 | 0.00 | 36.7 | 11.17 / 20.30 |
| Ragsdale 2023 merger (deCODE 2019) | 4320 | 393 / 323 / 3139 / 956 | 3.282 (0.03) | 137 | 12 / 13 / 75 / 38 | 4.76 | 54.8 | 14.86 / 29.65 |
| Ragsdale 2023 merger (pyrho YRI) | 4127 | 341 / 300 / 3220 / 730 | 4.411 (0.026) | 61 | 11 / 2.69 / 37 / 13 | 2.01 | 49.3 | 14.73 / 27.71 |
| Ragsdale 2023 merger + gene conversion (pyrho YRI) | 2776 | 177 / 174 / 2228 / 399 | 5.58 (0.012) | 4.31 | 0.22 / 0.00 / 3.86 / 2.07 | 0.00 | 37.2 | 14.44 / 24.26 |
| Cousins et al. 2025 (deCODE 2019) | 5975 | 180 / 173 / 5176 / 858 | 6.03 (0.086) | 540 | 13 / 12 / 456 / 62 | 5.74 | 86.1 | 15.07 / 37.31 |
| Cousins et al. 2025 (pyrho YRI) | 6469 | 139 / 119 / 5802 / 794 | 7.305 (0.083) | 376 | 11 / 3.73 / 333 / 30 | 4.25 | 71.4 | 15.16 / 33.86 |

Chart: [figures/supporting/part6_summary.png](../../figures/supporting/part6_summary.png). Panel A: per-genome counts. Panel B: the neither/both mix before and after the type-metric fix. Panel C: genome-wide spread of 34-kb divergence.

**What the table shows:**
- **Ragsdale 2023 continuous migration** fails on the extreme tail: 0 Denisovan-looking stretches at >=34.15 per genome, and its everyday windows are "younger" than real ones (p50 11.2-11.3 vs real 13.34).
- **Without gene conversion**, the Ragsdale 2023 merger and Cousins et al. 2025 models make about **11-13 Denisovan-looking stretches at >=34.15 per genome**, close to the real 12 (verified) or 16 (Tier-1). But they make far too many deep stretches overall: 4,127-6,469 per genome vs 203 verified (312 Tier-1), about 13-21 times too many. Cousins et al. 2025 also makes 376-540 extreme stretches of all types vs 92-93 real.
- **With gene conversion** (Ragsdale 2023 merger, pyrho YRI), the extreme tail collapses: extreme stretches of all types fell 93% (61.2 to 4.3, vs 92-93 real); Denisovan-looking extreme stretches fell 98% (**10.7 to 0.2**, vs 12-16 real); Denisovan-looking extreme stretches at 10-15% frequency fell to 0.0 (vs 8-11 real). Deep stretches of all types fell only 33% (4,127 to 2,776), still about 9 times the real Tier-1 count (312) and about 14 times the verified catalog (203).
- **Genome-wide spread** (masked 34-kb windows): real 1000G AFR random windows (400 drawn, 156 kept) p50 13.34, p90 20.94, p95 24.37, p99 31.34. The merger and Cousins models without gene conversion run slightly "older" than real at the median (p50 14.7-15.2). Adding gene conversion pulls the Ragsdale merger's upper tail below real (p99 24.26 vs 31.34). The real sample is small, so its p99 is noisy.

**Bottom line:** the origin of chr10 block D is **unresolved**. Without gene conversion, the two structured-ancestry models (Ragsdale 2023 merger, Cousins et al. 2025) reproduce the number of extreme Denisovan-looking stretches but overproduce deep stretches overall. With realistic gene conversion, the Ragsdale 2023 merger loses almost all of its extreme tail. Cousins et al. 2025 has not yet been run with gene conversion, and real-data effects (phasing, filtering, reference bias) have not been ruled out as part of the gap. A ghost group remains one possible explanation among others; none is established.

## AI review note (Google AI Studio, gemini-4-neon; needs checking)

An AI model was asked to review part 6. It is not a result, and AI models can be wrong. Its main points:
- Solid: the type-metric fix, the finer maps with matched masks, and the corrected recombination description of block D.
- Caveats: the simulated deep-stretch counts stay about 9-20 times the real Tier-1 count; the simulated median divergence is a little higher than real (p50 about 14.4-15.2 vs 13.34); the real random-window sample (n=156) is too small for a stable p99; simulations lack phasing switch errors, mapping/reference bias and dropouts; gene conversion was tested on only one model.
- On gene conversion: short conversion tracts can wear down the divergence of old stretches without breaking the 34-kb window apart, which would trim the extreme tail more than the deep count. It also noted that conversion applied uniformly may be too strong in below-average recombination regions, and published conversion-rate estimates vary.
- Suggested next steps, ranked: (1) a larger real-genome baseline of 34-kb divergence plus a real-vs-simulation pipeline check (mutation-rate calibration, block rule, phasing switch errors); (2) run Cousins et al. 2025 with gene conversion, plus a gene-conversion rate sensitivity test on the Ragsdale merger; (3) download and check the TRACE data archive (Zhang et al. 2026, Zenodo 10.5281/zenodo.19685110, 1.76 GB, reachable again on 18 Dec 2026, not downloaded).
- Note: the AI review called the Cousins et al. 2025 model a "ghost population model"; it is a structured-ancestry model of deep structure shared by all modern humans, not a ghost-group model.

## Sources (open data)
- Ragsdale AP et al. A weakly structured stem for human origins in Africa. Nature 617:755-763 (2023).
- Cousins T, Scally A, Durbin R. A structured coalescent model reveals deep ancestral structure shared by all modern humans. Nature Genetics 57:856-864 (2025).
- Halldorsson BV et al. Characterizing mutagenic effects of recombination through a sequence-level genetic map. Science 363:eaau1043 (2019) (deCODE 2019 map).
- Spence JP, Song YS. Inference and analysis of population-specific fine-scale recombination maps across 26 diverse human populations. Science Advances 5:eaaw9206 (2019) (pyrho maps).
- Kong A et al. Fine-scale recombination rate differences between sexes, populations and individuals. Nature 467:1099-1103 (2010) (deCODE 2010 map).
- Archaic FilterBed masks: MPI-EVA (Denisova, Vindija 33.19).
- 1000 Genomes Project Consortium, Nature 526:68 (2015); strict accessibility mask.
- msprime: Baumdicker et al. 2022. Demes: Gower et al. 2022.

## Downloads

About 0.52 GB logged for this stage (maps, archaic masks, 1000 Genomes streams), under the 2 GB ask-first limit. Large raw simulation and re-score files (about 30-80 MB each) and the map and mask files are kept off-repo; only compact summaries are here.

## Files
- sim_followup5.py, sim_followup4_base.py: simulations (map choice, optional gene conversion, masked and unmasked evaluation).
- rescore_catalogmetric.py: re-scores windows with the fixed catalog type metric (and keeps the old metric for comparison).
- summarize5.py, summarize_rescore_final.py: summaries with stratum reweighting and the real Tier-1 counts.
- dbo_distribution.py, real_random_windows.py: genome-wide 34-kb divergence spread, real vs simulated.
- mapstats.py, build_joint_mask.py: map statistics at block D; archaic joint mask.
- plot_part6_summary.py: summary chart.
- results/summary5_final_rescore.json, results/dbo_distribution_real_vs_sim.json, results/results_mapstats.json.

- design/design.json: the sampled 5-Mb segments (from part 5) used by the simulations. The scripts expect it at ../followup4/results/design.json and the model files at ../followup3/models (a link to ../followup2/models/demes_models, which is in this repo under catalog/followup2/models/). Map and mask files are not in the repo; see Sources.
