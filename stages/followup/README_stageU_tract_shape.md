# Stage U: tract-shape test of TRACE "shared by all humans" Ghost calls (chr18-22, YRI)

Status: **untested hypothesis work**, run 17 Dec 2026 (ET) for the project lead. Open data only, free local Python, 0 paid AI Studio calls, no cloud agents. "Ghost group" means an unsampled, deeply diverged ancestral population, not a named species.

## Question
Do the tracts that TRACE (Zhang et al. 2026) calls "Ghost" and shares across all six human groups look like (1) a real, old all-human ghost pulse, (2) a mixture dominated by false calls / ordinary deep coalescent tails (the Stage D/F2 reading), or (3) two separate ghost lines (all-human plus a West-Africa-only one)?

## Method (code in stageU/)
- **Real data.** Yoruba (YRI, 108 individuals) TRACE Ghost tracts (threshold 0.15, >=50 kb) on chr18-22 were lifted hg38 to hg19 (UCSC chain) and given a class: **S** = at least 50% inside the all-six-population shared set (230 tracts, 24 shared loci), **P** = inside the YRI-private set (234 scored), **O** = other (614 scored). **N** = 2,354 matched random control segments with no TRACE call on either haplotype. 1000 Genomes phase 3 YRI biallelic SNPs were range-streamed for the 24 shared loci plus 36 random 1-Mb blocks (each with 100-kb flanks).
- **Statistic (phase-robust).** For a call on one haplotype I score both haplotypes of that person and keep the one with the larger mean divergence to 98 other YRI haplotypes. **R** = divergence inside the tract / mean of the two 100-kb flanks. Also: length above the 50-kb minimum, edge sharpness J, a 28-bin profile (10 left flank, 8 inside, 10 right flank), nearest-relative distance. Confidence intervals are block-level cluster bootstraps.
- **Simulations.** Stage B/D/F msprime 1.4.5 models (Gravel 2011 demography + ghost pulses; Ragsdale 2023 demes models), the Stage D/F TRACE-like caller proxy (crossing branch, >=50 kb), 600 Mb per model, the same statistic, the same S/P/O/N classes. Models: all-human ghost (A), both lines (B), two-source (D2, D3), West-Africa-only ghost (Y, B2), Ragsdale A1/A2, no ghost (N_base).
- **Mixture estimate.** pi = (R_real - R_false)/(R_ghost - R_false), with R_false = 1.18 (called tracts in the no-ghost model) and R_ghost taken from the four ghost-carrying models (1.65-2.13). Length-based pi is shown too but is unreliable (see limits).

## Results
| class | n | R (95% CI) | length above 50 kb | edge sharpness J |
|---|---|---|---|---|
| real S (shared) | 230 | **1.39** (1.23-1.55) | 21 kb | 0.78 |
| real P (YRI-private) | 234 | 1.32 (1.22-1.42) | 18 kb | 0.66 |
| real O (other) | 614 | 1.29 (1.18-1.40) | 24 kb | 0.74 |
| real N (random controls) | 2,354 | 1.085 (1.06-1.12) | 21 kb | 0.30 |
| sim S, all-human ghost A | 780 | 1.83 (1.68-2.05) | 28 kb | |
| sim S, two-source D2 / D3 / both B | 426/185/610 | 1.72 / 1.75 / 1.88 | 31-39 kb | |
| sim P, WA-only Y / B2 | 776/501 | 1.59 / 1.50 | 16 / 12 kb | |
| sim S, no ghost (false calls) | 165 | ~1.0 (very wide) | 4 kb | |

1. **The calls are real structures, not noise.** Called tracts are 0.2-0.3 more divergent than matched controls (S-N 0.17 to 0.42, P-N 0.14 to 0.35, 95% CI) and have sharp edges (J 0.66-0.78 vs 0.30). Edge shape matches the simulated caller proxy qualitatively (panel B).
2. **They are about a third to a half as deep as the ghost models predict.** Real S 1.39 vs 1.7-2.1 in every ghost model. A pure "all calls are genuine deep lineages" model is disfavoured for the whole set.
3. **Depth rises with TRACE confidence in the shared set.** S tracts by TRACE posterior: <=0.97 R 1.26 (n=125), 0.98 R 1.44 (n=50), >=0.99 R 1.69 (n=55, CI 1.38-1.82). The top bin matches the ghost models; the bottom bin is close to false-call depth. This is the mixture signature (a genuine core plus many shallow calls). In YRI-private and other tracts there is no clear gradient (P+O: 1.25, 1.41, 1.29).
4. **Depth-implied genuine share** (pi, R-based): S ~0.35 (range 0.06-0.82), P ~0.26 (0.04-0.60), O ~0.21 (0-0.56); S at posterior >=0.99 ~0.7. Length-based pi is higher (0.46-0.67) but length is not informative here because real false calls are not short.
5. **No separate deeper West-Africa-only line is visible.** P is not deeper or longer than S or O (S-P R difference -0.12 to +0.24; S-P length difference -8 to +17 kb). Models with a real WA-only ghost line put P at 1.5-1.9, above the real P interval for the 1.5-1.6 variants, but power to tell A from D2 or from "A plus false calls" is low (they overlap in R).

## Verdict (untested hypothesis, mainstream framing)
- Best reading: **a mixture**. The highest-confidence shared tracts look like genuine deep (ghost-like) lineages; the lower-confidence majority look shallow, as ordinary deep coalescent tails or false calls would.
- A pure, uniformly genuine old all-human pulse across all 230 shared tracts is disfavoured.
- Tract shape does **not** separate "all-human ghost plus false calls" from "two-source" models, and shows **no positive signal for a separate West-Africa-only line**. Estimate for two separate lines stays about **1.5-2.5 out of 10**, perhaps a notch lower (P not deeper than S).

## Stage E depletion paradox
If shared tracts were mostly false calls, the Stage E gap (shared tracts depleted of high-frequency alleles shared with Vindija) should be weakest in the most confident tracts. Stage E found the opposite (more negative at high posterior), and Stage U says the high-posterior tracts are the genuinely deep ones. So **the false-call mixture alone does not explain the depletion**; depth and depletion rise together. An exploratory check on the 28 shared units on chr18-22 with scored carriers agrees in direction (gap -0.49 in the deeper half vs -0.17 in the shallower half, difference CI -1.35 to +0.78) but is far too small to be informative. This is a pointer, not a result.

## Limits
- The simulated caller is a proxy for TRACE, not TRACE. Real data carry phasing switch errors, no accessibility mask, and about 2x higher flank divergence than the sims, so only ratios and contrasts are used.
- Only chr18-22 and 24 shared loci (1.8 Mb); S CIs are wide. Some sim classes (N_base S, Ragsdale A1/A2 P, Y S) have small n.
- Implied genuine share (0.3-0.6 by depth) is lower than the Stage F2 range (>=0.85-0.9). I do not claim these conflict: the methods weight different things and the depth ratio is sensitive to the caller proxy.
- Possible CNV/mapping artifacts in individual tracts are not excluded (see Stage T).

## Bytes
Stage U streamed **411.71 MB** (1000G range requests; log stageU/bytes_U.log) plus ~31 MB pip packages (msprime, demes) = ~0.44 GB. Cumulative about 45.23 GB (upper bound ~47.4 GB) of the 50 GB cap. No Zenodo access was needed.

## Files
stageU/{ulib,prep_U,fetch_U,stats_U,analyze_real_U,sim_U,summ_U,compare_U,unit_gap_U,plot_U}.py, stageU/results/{stageU_tract_shape.json, stageU_unit_gap.json, real_records.npz, real_meta.tsv}, stageU_tract_shape.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*.

## Sources
- Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874 (corrected 11 Sep 2026); TRACE tracts: Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0).
- 1000 Genomes Project Consortium 2015, Nature 526:68-74 (phase 3 VCFs, public).
- Gravel et al. 2011, PNAS 108:11983 (demography).
- Baumdicker et al. 2022, Genetics 220:iyab229 (msprime).
- Ragsdale et al. 2023, Nature 617:755 (weakly structured stem models used in Stage F).
- Durvasula & Sankararaman 2020, Sci Adv 6:eaax5097 (West African archaic signal).
- Kent et al. 2002 / UCSC hg38ToHg19 liftOver chain.
- Earlier stages: README_stageA-H, stageT.
