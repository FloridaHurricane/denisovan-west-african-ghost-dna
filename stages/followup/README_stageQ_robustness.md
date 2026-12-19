# Stage Q: is the Neanderthal-minus-Denisovan excess driven by a few windows? (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 06:25–06:45 ET, on the shared box. **No downloads**, no paid or AI Studio calls. Only saved files were used. A "ghost group" means an unsampled lineage, not a named species.

## What could be tested from saved files (stated honestly)
- **Yoruba, 150 Africa-private windows: Vindija 33.19 per-window counts are saved** (stage I, stageI_real_windows.json). They are the rows stage N used. Recomputed here: Vindija A +0.602 and N_out/N_H 3.49, exactly stage N's +0.60 and 3.49.
- **Denisova and Altai per-window counts are NOT saved.** They lived in stage N's scratch folder, which was deleted at the end of stage N. So the **paired** Vindija−Denisova difference cannot be recomputed window by window. Every "excess" below is Vindija's A minus Denisova's **aggregate** A (Yoruba +0.34 [+0.13, +0.55]), with unpaired SEs. That is cruder than the paired stage N value (+0.26 [+0.02, +0.50]).
- **San+Mbuti, 87 Africa-private windows: no per-window archaic counts are saved** for the stage L2/N pipeline. The earlier stage L pipeline saved Vindija counts for only **16 of the 87**. They are shown as an illustration only.
- **Problem-region flags available:** stage I's segmental-duplication flag (UCSC genomicSuperDups, hg19), its count of Hardy–Weinberg heterozygote-excess sites, and the hg19 MHC coordinates (chr6:28.48–33.45 Mb). Per-window archaic mappability is not saved. Stage N had already applied the common archaic call mask, GQ, depth and homozygous-only filters, and the excess held under all of them.

## Method (stageQ/analyze_Q.py)
- **Contribution** of each window to A's numerator: c = (N_out − N_in) − A·(N_out + N_in). The contributions sum to 0.
- **Influence:** leave-one-out (LOO) change in A.
- **Drop the top 1, 3, 5, 10, 15 and 20 contributors**, with a 1-Mb block jackknife as in stage N. Also the "breakdown" count: how many top contributors must go before Vindija A falls to Denisova's +0.34.
- **Per chromosome:** A per chromosome and leave-one-chromosome-out.
- **Heterogeneity:** χ² against a homogeneous binomial, plus a parametric bootstrap (2,000 draws) for the largest single contribution.
- **Flags:** windows marked segdup, HWE ≥ 2 sites or MHC; a "clean" rerun without them; clustering within 1-Mb blocks.

## Results: Yoruba, Vindija side (150 windows, 50 blocks)
- **No single window matters.** LOO keeps A between +0.593 and +0.637. The largest single upward influence is +0.009 on A = +0.60.
- **The strongest single windows pull A *down*, not up.** Panel (b) has a long negative tail down to −0.035.
- **Dropping the top contributors:**

| Top windows dropped | Vindija A (± SE) | Implied excess vs Denisova aggregate (± SE) |
|---|---|---|
| 0 | +0.60 ± 0.08 | +0.26 ± 0.13 |
| 1 | +0.59 ± 0.09 | +0.25 ± 0.14 |
| 3 | +0.58 ± 0.09 | +0.24 ± 0.14 |
| 5 | +0.56 ± 0.09 | +0.22 ± 0.14 |
| 10 | +0.53 ± 0.09 | +0.18 ± 0.14 |
| 15 | +0.48 ± 0.10 | +0.14 ± 0.14 |
| 20 | +0.44 ± 0.10 | +0.10 ± 0.15 |

- **Breakdown:** **32 of 150 windows (21%)** have to be removed, always the strongest supporters first, before Vindija A falls to Denisova's +0.34.
  - The signal is broad. The top 10 windows hold 22% of the positive contribution and 18% of the informative sites.
  - With unpaired SEs the 95% CI of the implied excess already touches 0 before any window is dropped. The paired SE in stage N is smaller.
- **Per chromosome:**
  - Leave-one-chromosome-out keeps A between **+0.57 and +0.66**.
  - Most chromosomes with ≥ 5 windows are positive. Chromosome 1 is +0.54, 2 is +0.58, 7 is +0.76, 15 is +0.72 and 20 is +0.60.
  - Chromosome 21 (10 windows) is −0.03 and chromosome 5 (8 windows) is +0.22. Removing either raises A.
- **The top 10 windows** each have 10–17 "outgroup-direction" sites and no "in" sites. They lie on chromosomes 2, 14 (two adjacent), 10, 13, 9, 11, 1 and 20.
  - None is a segdup, HWE or MHC window, and none is extreme in d_XY (0.0027–0.0058).
  - The two chromosome 14 windows (69.835 and 69.850 Mb) are neighbours and probably one locus.
- **Flags across all 150 windows:** 3 segdup, 1 HWE ≥ 2 and 1 MHC. **Clean set (145 windows): A +0.60 ± 0.08, implied excess +0.26**, unchanged.
- **Clustering:** at most 7 windows share one 1-Mb block (chr15:96 Mb, chr21:26 Mb, chr2:22 Mb). The block jackknife already accounts for this.
- **Heterogeneity:** windows vary much more than a homogeneous binomial would (χ² 635 on 143 df). That is expected, because each window is one genealogy, not independent sites, and it is why a block jackknife is used. The largest single contribution is only modestly above the binomial expectation (bootstrap p = 0.03).

## San+Mbuti (illustrative only: 16 of 87 windows, earlier stage L pipeline)
- Vindija A is +0.67 [+0.48, +0.86] (7 blocks). Dropping the top 3 gives +0.51; dropping the top 5 gives +0.38.
- With 16 windows each one weighs a lot, so this says little about the 87-window result.

## Plain verdict (untested hypothesis)
- **On the Neanderthal (Vindija) side, the Yoruba excess is broad, not driven by a few windows.**
  - Dropping the 1, 3, 5 or 10 strongest windows leaves an implied excess of +0.25, +0.24, +0.22 and +0.18.
  - No chromosome drives it.
  - Known problem regions do not explain it.
- **The paired Vindija−Denisova check per window could not be done**, because Denisova's per-window counts were deleted with stage N's scratch. It remains open whether a few windows with unusually *low* Denisova A drive part of the gap.
- **Effect on "same line vs separate lines":** the "a few bad windows" explanation is weakened on the Neanderthal side. So the stage P tension stands: single-ghost-group models predict about 0, and the real value is about +0.25. The small lean toward "separate lines, or an unmodelled factor" from stage P is unchanged to very slightly firmer. It is still not decisive: about 2–2.5σ, one statistic, and the Denisova side is unchecked.

## Next step (needs the project lead's OK: download)
Re-fetch only what is needed for the paired per-window check, and this time **save the per-window counts to results/**. Estimates from stage N's byte logs:

| Item | Size |
|---|---|
| Yoruba: Denisova over the 150 windows | about 0.09 GB |
| Yoruba: 1000 Genomes regions and indexes | about 0.06 GB |
| San+Mbuti: gnomAD regions | about 0.16 GB |
| San+Mbuti: Vindija + Denisova | about 0.10 GB |
| San+Mbuti: chains, UCSC sequence and indexes | about 0.03 GB |
| **Total** | **about 0.44 GB**, hard stop 0.6 GB (Altai skipped) |

The project total would go from about 44.5 to about 44.9 GB of 50.

## Resources
- 0 GB downloaded; less than 1 minute of CPU; 1 worker.
- No scratch was created beyond results/.
- Same error twice: none.

## Files
- **Code:** stageQ/{analyze_Q,plot_Q}.py
- **Results:** stageQ/results/stageQ_robustness.json, analyze_Q_stdout.txt
- **Plot:** stageQ_robustness.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*

## Sources
- Prüfer K et al. 2017. Science 358:655 (Vindija 33.19 and snpAD).
- Meyer M et al. 2012. Science 338:222 (Altai Denisovan).
- 1000 Genomes Project Consortium 2015. Nature 526:68.
- Bailey JA et al. 2002. Science 297:1003 (segmental duplications; UCSC genomicSuperDups track).
- Stage I, K, L2, N and P READMEs in this folder.


---

## Stage Q2: PAIRED per-window check (Vindija − Denisova), run 17 Dec 2026, about 06:30–06:55 ET

**What was fetched.** Only what the paired check needed, with the project lead's standing approval. Altai was skipped.
- **Yoruba:** Denisova at the 150 windows, plus 1000 Genomes regions and indexes: **0.146 GB**.
- **San+Mbuti:** gnomAD HGDP+1KG regions, Vindija and Denisova at the 87 windows, plus chains and indexes: **0.145 GB**.
- **Total 0.291 GB** (hard stop 0.6 GB). No errors and no budget stops. Scripts: stageQ/q2/fetch_Q2_{yri,san}.py (stage N's fetchers with Altai removed); byte logs in stageQ/q2/.
- Licences and sources are as in stage N: MPI-EVA snpAD VCFs (Prüfer et al. 2017; Ft. Lauderdale terms), 1000 Genomes phase 3 (2015), gnomAD HGDP+1KG (Koenig et al. 2024), UCSC chains.
- Raw scratch and the venv were deleted afterwards.

**Saved permanently.** Compact per-window tables of [N_out, N_in, N_H] for Vindija and Denisova, the clade-split checks and the flags:
- stageQ/results/stageQ2_perwindow_yri.json (32 KB)
- stageQ/results/stageQ2_perwindow_san.json (19 KB)

**Reproduction check.** Paired Vin−Den is **+0.263 [+0.02, +0.50]** for Yoruba and **+0.246 [+0.05, +0.44]** for San+Mbuti, the same as stages K/N and L2/N.

**Paired results (dA = Vindija − Denisova; 95% CI from the 1-Mb block jackknife)**

| | Yoruba (150 windows, 50 blocks) | San+Mbuti (87 windows, 37 blocks) |
|---|---|---|
| all windows | +0.26 [+0.02, +0.50] | +0.25 [+0.05, +0.44] |
| leave-one-out range | +0.24 to +0.30 | +0.21 to +0.28 |
| drop top 1 | +0.24 [+0.01, +0.46] | +0.21 [+0.05, +0.37] |
| drop top 3 | +0.18 [−0.04, +0.40] | +0.15 [+0.00, +0.29] |
| drop top 5 | +0.13 [−0.07, +0.32] | +0.09 [−0.03, +0.21] |
| drop top 10 | **+0.02 [−0.15, +0.19]** | **−0.01 [−0.11, +0.09]** |
| breakdown: windows to drop before dA ≤ 0 | **12 (8%)** | **10 (11%)** |
| windows to drop before the 95% CI includes 0 | 2 | 4 |
| share of positive contribution in top 10 | 63% (sign-flip null median 56%, p = 0.06) | 83% (null median 64%, p < 0.001) |
| leave-one-chromosome-out | +0.21 to +0.35 | +0.18 to +0.29 |
| clean (no segdup / HWE ≥ 2 / MHC) | +0.27 ± 0.13 (145 windows) | +0.25 ± 0.10 (85 windows) |

- **What the top windows look like.** Each is a strongly discordant window. Vindija carries only the major clade's derived alleles (for example 12 out, 0 in), while Denisova carries the minor clade's derived alleles (0 out, 11–14 in). In those genealogies the African minor clade groups with the Denisovan and the major clade with the Neanderthal.
- **The same loci show up in both panels.** Four of the ten top windows are shared between Yoruba and San+Mbuti: chr10:66.44 and 66.50 Mb, chr15:60.02 Mb, and chr20:6.34/6.36 Mb (hg19). The two panels are therefore not independent evidence at these loci.
- **Dropping the union of both top-10 lists (±100 kb) from both panels:** Yoruba −0.09 (128 windows), San+Mbuti −0.01 (74 windows).
- **Flags.** None of the top windows is a segmental duplication, HWE or MHC window. Gene annotation of these loci has not been checked.
- **Two Vindija/Denisova readings disagree.** Stage Q looked at Vindija alone with Denisova fixed, and the excess looked broad (32 windows to break). It isn't. The paired gap comes from Denisova being strongly "in" at a few loci where Vindija is strongly "out".

### Plain verdict (paired; untested hypothesis)
- **The +0.25 is driven by a few loci.** About 10 windows, 8–11% of each set and partly the same loci in both panels, carry essentially all of it. Without them the Neanderthal−Denisovan difference is about 0 in both Yoruba and San+Mbuti.
- It is not explained by segmental duplications, HWE outliers or the MHC. It is not one chromosome, and it is not a single window.
- **Same line vs separate lines: the lean toward "separate lines" from stages N–P mostly goes away.**
  - A gap carried by a handful of loci fits locus-level explanations better than a population-wide second ghost group. Those explanations include incomplete lineage sorting at a few deep genealogies, local Denisovan-like haplotypes, balancing selection, or local data problems.
  - So the odds go back to roughly where they were before stage N: essentially even, decided by the other lines of evidence (stages B–K), not by this statistic.
  - The few loci themselves are an interesting, untested lead: African minor clades that share derived alleles with the Denisovan.

### What remains free
1. **Annotation of the ~10 loci:** genes, recombination rate, known balancing-selection or archaic-introgression catalogues. A few kilobytes of UCSC REST lookups (tiny but still a network fetch; under the cap).
2. **Concentration null in simulations:** regenerate stage P baseline simulations (about 5 s per chunk, no download) and ask how often single-ghost-group models put ≥63–83% of a positive dA in the top 10 windows. This tests whether "few loci" is unusual or expected under ILS.
3. Beyond that, the free modelling avenues for this statistic are exhausted.

**Resources (Q2):**
- **Download:** 0.291 GB. Project total now about 44.75 GB of 50 (upper bound about 47.0).
- **Compute:** at most 3 workers (2 San, 1 Yoruba). RAM well under 8 GB. Peak scratch under 0.5 GB, deleted.
- **Rules:** no paid calls; same error twice: none.

**Files:**
- **Code:** stageQ/{analyze_Q2,plot_Q2}.py, stageQ/q2/{fetch_Q2_yri,fetch_Q2_san,lib_Q2,prep_Q2}.py
- **Results:** stageQ/results/stageQ2_paired.json, stageQ2_concentration.json, analyze_Q2_stdout.txt, and the per-window tables
- **Plot:** [../figures/main/stageQ2_paired.png](../figures/main/stageQ2_paired.png)

