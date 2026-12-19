# Stage K2: D&S-style gap with more control pieces (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 04:30–05:05 ET, on the shared box. Everything here is exploratory work on an **untested hypothesis**. A "ghost group" means an unsampled lineage, not a named species. Free tools only; paid or AI Studio calls: 0.

**Question.** Stage K measured the Durvasula & Sankararaman 2020 (D&S)-style high-frequency gap with a Denisovan filter, but could stream only 79 of the 233 random control pieces (20 Mb of 60 Mb), because of its 2 GB cap. This stage re-streams Denisovan calls for all 396 TRACE-unit pieces and as many control pieces as the 1.5 GB hard stop allows, and reruns the gap for every filter and split.

## Design (same as stage K; stage H machinery hlib.py)
- **Gap:** 514 TRACE shared_all6 units against K = 10 matched controls per sub-unit. Frequencies are 1000 Genomes AFR (1,322 haplotypes) projected to 100. The statistic is the mean of the >80% (below 100%) bins divided by the mean of the 20–80% bins; the gap is shared minus controls. The CI is a 2,000-resample bootstrap over units.
- **Filters:** all derived alleles (unfiltered); Denisova-derived (weight 1 homozygous, 0.5 heterozygous); Vindija-derived; derived in both archaics; Denisova-only (not Vindija); and a new **Vindija-only** (Vindija-derived with a called Denisovan ancestral genotype).
- **Controls:** matched on Vindija covariates and, separately, on Denisova covariates (call rate, derived density).
- **Data:** the snpAD re-call of the Altai Denisovan (Prüfer et al. 2017; Meyer et al. 2012; MPI-EVA public release, "freely available", Ft. Lauderdale principles; see README_stageN_altai.md for the terms check), at every stage H 1000 Genomes site, plus the number of called positions per 1-kb bin.
- **Seeded order:** control pieces are streamed in the same seeded random order as stage K (seed 20261217), so the first 79 are stage K's.
- **Check:** the 79-piece rerun reproduces stage K to the third decimal, for example Denisova-derived −0.190 [−0.472, +0.114] and both-archaics −0.412 [−0.791, +0.014]. This confirms the re-fetched Denisovan calls match the old ones.
- **Why 138 of 233, not all:** the 396 TRACE pieces alone cost 0.715 GB (about 25 MB per Mb of Denisovan VCF) and each control piece averages 5.3 MB. The 1.45 GB stop (hard stop 1.5 GB) ended after 138 control pieces (35.5 of 60 Mb). The all-233 run needs about 1.9 GB, so it did not fit.

## Results (controls matched on Denisova covariates; Vindija-covariate matching in brackets; gap with 95% CI)
| Filter | Stage K (79 pieces) | K2, same 79 (re-fetched) | **K2, 138 pieces** | K2, 138 pieces, Vindija-matched |
|---|---|---|---|---|
| unfiltered (all derived) | −0.061 [−0.151, +0.034] | −0.061 [−0.151, +0.034] | **−0.061 [−0.144, +0.027]** | −0.054 [−0.137, +0.032] |
| Denisova-derived | −0.190 [−0.472, +0.114] | −0.190 [−0.472, +0.114] | **−0.281 [−0.549, +0.004]** | −0.253 [−0.521, +0.033] |
| Vindija-derived | −0.330 [−0.625, −0.020] | −0.330 [−0.625, −0.020] | **−0.301 [−0.569, −0.006]** | −0.275 [−0.542, +0.019] |
| both archaics derived | −0.412 [−0.791, +0.014] | −0.412 [−0.791, +0.014] | **−0.426 [−0.790, −0.022]** | −0.396 [−0.761, +0.008] |
| Denisova-only (not Vindija) | +0.088 [−0.106, +0.305] | +0.088 [−0.106, +0.305] | **−0.052 [−0.252, +0.165]** | −0.032 [−0.234, +0.187] |
| Vindija-only (not Denisova) | not run | −0.397 [−0.614, −0.154] | **−0.231 [−0.421, −0.029]** | −0.227 [−0.418, −0.025] |

- Denisova-derived alleles per called site are enriched ×1.31 in TRACE shared tracts against controls (stage K: ×1.34).
- Denisova calls cover 52% of the 1000 Genomes sites in these pieces (stage K: 43%, over fewer pieces).
- CI widths shrank only about 6% (Denisova-derived 0.586 → 0.553). The bootstrap is dominated by variation among the 514 TRACE units, which the extra controls do not reduce.

## What it means (plain verdict)
- **The depletion is not specific to Vindija.**
  - In stage K the Denisova-filtered gap looked weaker (−0.19) than the Vindija-filtered one (−0.33), with a CI crossing zero.
  - With more controls the two agree: −0.28 [−0.55, +0.00] with the Denisovan and −0.30 [−0.57, −0.01] with Vindija.
  - The unfiltered gap stays near zero (−0.06 [−0.14, +0.03]).
- **It lives in alleles that the Neanderthal carries.**
  - Both archaics: −0.43 [−0.79, −0.02].
  - Vindija-only: −0.23 [−0.42, −0.03].
  - Denisova-only: −0.05 [−0.25, +0.17], consistent with zero.
  - Stage K's "vanishes at Denisova-only alleles" holds and now also shows up in the Vindija-only split.
  - This lines up with stage N (the Neanderthal-lineage-wide polarity excess), but it is the same sign and not independent evidence of a cause.
- **On "same line vs separate lines": essentially unchanged, a slight tilt toward "same line / single deep source".**
  - Stage F's all-human ghost-group models (for example C +1.15, D2 +0.39) gave a positive gap, while the single-source Ragsdale and no-ghost models gave a negative one. The observed gap is negative and robust to the controls, the archaic filter and the matching covariates.
  - Because the sign is the same everywhere and the Denisova-filtered CI still touches zero (+0.004), this is not decisive.
  - The extra controls did not tighten the CIs enough to change any reading.

## Caveats
- Only 138 of 233 control pieces (35.5 of 60 Mb) fit under the 1.5 GB hard stop. The set is a seeded random subset, not all pieces.
- The Vindija-only split uses a called-ancestral Denisovan genotype, so it conditions on Denisova being called; the Denisova-only split uses "Vindija not derived" (ancestral or uncalled), as in stage K. The two are not exact mirrors.
- CIs are bootstrap over units and ignore uncertainty in the matching (K = 10 controls per sub-unit).
- Frequencies come from 1000 Genomes AFR (1,322 haplotypes) projected to 100; Mandenka/Biaka-style sub-populations were not re-run.
- The statistic and the TRACE units are those of stages E and H (TRACE paper under review at the time of writing).

## Bytes and resources
- **Downloaded: 1.449 GB** (stageK2/bytes_K2.log): 396 TRACE pieces 0.715 GB, 138 control pieces 0.731 GB, indexes 0.003 GB. Hard stop 1.5 GB; limit set at 1.45 GB.
- Peak 4 workers box-wide (this fetch used 1 worker). Peak box-wide RAM about 5.1 GB, my processes under 0.6 GB each.
- Paid or AI Studio calls: 0.

## Files
- **Code:** stageK2/{fetch_K2,analyze_K2,plot_K2}.py (copies of the stage K fetcher and analysis with a Vindija-only split and a KSUB option for the stage-K-sized control subset)
- **Results:** stageK2/results/stageK2_gap_full.json, stageK2_gap_full_K79.json, analyze_K2_*_stdout.txt
- **Byte log:** stageK2/bytes_K2.log
- **Plot:** [../figures/supporting/stageK2_fullgap.png](../figures/supporting/stageK2_fullgap.png)

## Sources
- Durvasula A & Sankararaman S 2020. Sci Adv 6:eaax5097.
- Meyer M et al. 2012. Science 338:222.
- Prüfer K et al. 2014. Nature 505:43.
- Prüfer K et al. 2017. Science 358:655.
- The 1000 Genomes Project Consortium 2015. Nature 526:68.
- Zhang et al. 2026. Science 393 (TRACE; under review at the time of writing).
- Stage E, F, H and K READMEs in this folder.
