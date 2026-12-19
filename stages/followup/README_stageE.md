# Stage E: does the shared-tract depletion come from low-confidence TRACE calls? (UNTESTED HYPOTHESIS)

Date: 16 Dec 2026 (ET). Exploratory, not peer reviewed. Everything below is an untested hypothesis.

## Short verdict
- **The depletion does not shrink in the high-confidence TRACE tracts. It stays negative, and is somewhat more negative.** The gap is the YRI high-frequency excess in shared tracts minus matched controls (stage B: −0.21). For the top posterior tertile it is **−0.37 (95% CI −0.62 to −0.04)**; for tracts supported by posterior ≥ 0.95 in every population it is **−0.51 (−0.74 to −0.14)**. If low-confidence false calls drove the gap, those strata should sit near 0 or turn positive.
- The strata differences are **not statistically significant**. High minus low tertile is −0.25 (−0.58 to +0.12). So we cannot say the gap deepens with confidence, only that there is **no sign it is shrinking**. This favours "a separate source / structure" over "boring false calls" **for the posterior and length axes**, and does not prove it.
- **TRACE's own branch times could not be obtained (see the addendum at the end, which uses a GEVA allele-age proxy instead).** Original note: the branch-time half could not be run. Zenodo returned HTTP 403 ("unusual traffic from your network") on every request from this box (3 URL forms, plus the record page and API). No TRACE tarball bytes were read. The local per-segment table has no branch times, so the old-branch question is open. Posterior and length come from the earlier filtered copy (overlap/trace_filtered).
- The posterior axis is narrow. TRACE keeps only segments with posterior ≥ 0.9, and the unit-level mean ranges 0.925–0.99. The tertile cut points are about 0.96 and 0.97, so this is a weak confidence axis.

## Method
- Shared set: TRACE ghost-labelled segments, shared_all6 any-haplotype, rebuilt from the local tables (overlap/README.md). There are 507 hg38 segments (24.82 Mb), which become 514 hg19 units (24.81 Mb) after lift-over (UCSC hg38ToHg19 chain).
- Confidence per unit (1-kb bins, averaged over the ghost segments covering each bin in all six populations; bp-weighted tertiles):
  - post_mean: mean segment posterior over all six populations.
  - post_minpop: the lowest population mean posterior (all populations must be confident).
  - len_mean: mean length of the contributing segments.
  - n_minpop: haplotype support in the least-supported population.
  - Threshold sets: post_mean ≥ 0.97, post_minpop ≥ 0.95, and "strict" (all three above their medians).
- Data: S re-streamed (YRI genotype counts from 1000G phase 3 v5b plus Vindija33.19 genotypes, hg19, same filters as stage B). Controls rebuilt from the stage B random pool (233 jobs, 60 Mb). Per-site and per-bin tables are kept (see Files).
- Statistic and matching (stage B method, K = 10):
  - Statistic: YRI CSFS of Vindija-derived alleles, projected to 100 chromosomes. Excess = mean of bins >80% (below 100%) over mean of bins 20–80%.
  - Controls: matched per unit on length (1-kb bins) and five covariates (recombination, Vindija-callable fraction, SNP density, YRI-polymorphic density, plus Vindija-derived density in tier M2).
  - Bootstrap: 2,000 paired draws over units within each stratum.
- Differences from stage B:
  - 1-kb instead of 10-kb bins.
  - Units longer than 100 kb are split into ≤100-kb sub-units for matching.
  - The pool is the random windows only; the 50-kb flank pool is not re-streamed.
- Check: all-S gives S excess 1.18 (CI 1.04–1.35), matched control 1.42, **gap −0.24 (−0.40 to −0.05)**. This matches stage B (1.18 vs 1.39, gap −0.21). Using the fixed stage B pooled control, the all-S gap is −0.21.

## Results (tier M1; M2 and M0 give the same picture, see results/stageE_real.json)
| stratum | units | Mb | S excess (CI) | matched ctrl | gap (95% CI) |
|---|---|---|---|---|---|
| all | 514 | 24.8 | 1.18 (1.04–1.35) | 1.42 | −0.24 (−0.40 to −0.05) |
| post_mean low | 205 | 8.3 | 1.27 (1.11–1.45) | 1.39 | −0.12 (−0.30 to +0.08) |
| post_mean mid | 143 | 8.3 | 1.16 (0.89–1.50) | 1.39 | −0.23 (−0.54 to +0.15) |
| **post_mean high** | 166 | 8.3 | 1.13 (0.88–1.47) | 1.50 | **−0.37 (−0.62 to −0.04)** |
| post_mean ≥ 0.97 | 170 | 8.4 | 1.13 (0.88–1.45) | 1.50 | −0.37 (−0.64 to −0.04) |
| post_minpop low / mid / high | 215 / 160 / 139 | 8.2–8.3 | 1.21 / 1.21 / 1.15 | 1.48 / 1.34 / 1.45 | −0.27 / −0.13 / −0.30 |
| **post_minpop ≥ 0.95 (all pops confident)** | 112 | 6.3 | 0.98 (0.77–1.34) | 1.49 | **−0.51 (−0.74 to −0.14)** |
| len_mean low / mid / high | 222 / 159 / 133 | 8.2–8.3 | 1.25 / 1.25 / 1.08 | 1.38 / 1.49 / 1.39 | −0.13 / −0.23 / −0.31 |
| n_minpop low / mid / high | 253 / 169 / 92 | 8.2–8.3 | 1.28 / 1.15 / 1.15 | 1.38 / 1.46 / 1.43 | −0.10 / −0.30 / −0.28 |
| strict (3 axes above median) | 120 | 8.7 | 1.09 (0.81–1.45) | 1.43 | −0.33 (−0.67 to +0.06) |
| not strict | 394 | 16.1 | 1.25 (1.12–1.39) | 1.42 | −0.17 (−0.31 to −0.02) |

- Every one of the 12 tertile gaps is negative. The point estimates run from −0.10 to −0.51, and no stratum has a positive point estimate.
- High-minus-low tertile contrasts: post_mean −0.25 (−0.58 to +0.12), post_minpop −0.02 (−0.40 to +0.50), len_mean −0.18, n_minpop −0.19, strict vs not −0.17. None is significant, and the signs lean toward "more negative when confident".
- Against the fixed stage B pooled control (1.392), the post_mean tertile gaps are −0.13 / −0.24 / −0.26 (S-only CIs reach +0.06 for the high tertile). The conclusion is the same, but this variant is weaker evidence than the re-matched controls.
- Power is limited. Each tertile has about 8 Mb and 50–80 informative sites per middle bin, so CIs span about ±0.3. The strata cannot rule out a small shrinkage.
- Multiplicity: four tertile families, several thresholds and three matching tiers were run, so the stratum-level p-values (0.01–0.05) should not be read as confirmed discoveries.

## Check against the stage D simulations (README_stageD.md)
- **All-human ghost, TRACE-like calling:** the proxy predicts a clearly positive gap in every caller variant (+0.8 to +1.0, including span100kb long tracts). It gives no sign flip for stricter calling. The ≥5%-frequency stratum gives +0.1 to +0.7.
- **Contaminated calls (all-human mixed with non-ghost false calls):** the gap falls as the contaminated share π rises (+0.9 at π=0, ≈0 at about 0.55, −0.21 at about 0.75–0.8). Because false calls should concentrate in low-confidence strata, the contamination model predicts **gap rising toward 0 and positive with confidence**.
- **Observed:** the implied π is 0.67 (low), 0.77 (mid) and 0.90 (high tertile). This is crude, since simulated and real excess scales differ, and the CIs are wide, but implied contamination does not fall with posterior. Stage D's ≥ 75% non-ghost share is also hard to square with TRACE's reported posteriors (the lowest tertile still averages about 0.96) and FDR under 0.25% (preprint). Posterior reflects the HMM state only, so ILS-like or structure signals could still be called confidently.
- **What this leaves:** (a) the West African signal has a different source from TRACE's all-human ghost, such as West-Africa-specific or structured ancestry; or (b) shared "ghost" calls are mostly real signals of another kind (deep structure, ancient shared variation, selection) that TRACE labels confidently. Neither is tested here.

## Limits
- No branch-time stratification (Zenodo blocked); no TRACE per-segment t1s/t2s/DAF/ND00 columns.
- Posterior range is narrow and quantised to 0.01.
- Unit scores come from 1-kb bin averages (many units are 1–3 kb), so they are noisy.
- The pool excludes the stage B flank bins. Matching quality: S covariates are close to controls (YRI-polymorphic density 36 vs 32).
- Simulation comparison uses stage D's proxy (true genealogies, three populations), not SINGER ARGs or TRACE posteriors.
- Hypothesis-generating only.

## Sources
- Zhang Y, Biddanda A, Johnson S, O'Dushlaine C, Moorjani P. 2026. TRACE. Science 393:eaef8874, doi:10.1126/science.aef8874; preprint doi:10.64898/2026.03.03.709416; data Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0; not re-read this stage; the local posterior table comes from the earlier stream).
- Durvasula A, Sankararaman S. 2020. Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097.
- 1000 Genomes Project Consortium 2015, Nature 526:68. Prüfer et al. 2017, Science 358:655 (Vindija33.19). HapMap II map (Beagle plink GRCh37). UCSC hg38ToHg19 chain (Kent et al. 2002).

## Files
- Plot: [../figures/supporting/stageE_confidence_strata.png](../figures/supporting/stageE_confidence_strata.png)
- Scripts: stageE/build_units.py, fetch_E.py, elib.py, stageE_real.py, plot_E.py, save_bins.py
- Results: stageE/results/stageE_real.json, stageE_vs_stageD.json, S_units_confidence.tsv, S_bins_confidence.tsv.gz, unit_spectra.npz, plus the compact kept tables stageE_bins_hg19.npz and stageE_vindija_derived_sites_hg19.npz (per-1-kb-bin covariates, 101-bin projected CSFS and per-site YRI/Vindija data for S and the pool, 5.8 MB). These make a rerun possible without re-streaming.
- Logs: bytes_E.log, fetch_S.log, fetch_P.log, real_run.log. The per-segment posterior table is overlap/trace_filtered/ (4.6 MB, from the earlier stream).

## Data streamed
2.931 GB in total (bytes_E.log): S 1.23 GB including indexes, pool 1.68 GB, maps 0.024 GB, plus the 1.2 MB UCSC chain. Zenodo: 0 bytes (HTTP 403). Project total about 21.6 GB of the 22 GB cap.
Deleted: stageE/scratch (venv, hg19 per-piece arrays, tabix indexes, map files, chain).


---
# Addendum (16 Dec 2026, ET): branch-age (old vs young) half, using GEVA allele ages instead of TRACE branch times (UNTESTED HYPOTHESIS)

## Verdict
- **Old tracts are not less depleted than young ones; if anything they are more depleted.** Gap (shared minus matched controls) by age proxy, M1: young third **−0.09 (−0.32 to +0.20)**, middle third −0.15 (−0.35 to +0.06), **old third −0.39 (−0.71 to −0.01)**. Older half −0.32 (−0.56 to −0.02) against younger half −0.12 (−0.31 to +0.10). The old-minus-young difference is −0.30 (−0.72 to +0.15), which is **not significant**.
- If low-quality false calls caused the depletion, the young stratum should carry it and the old stratum should shrink toward 0. The data show the opposite direction, though not significantly. Together with the posterior strata above, **three confidence/age axes all fail to show the "boring false calls" signature.**
- Read this as **somewhat more likely a separate source or structured ancestry, not proven.** The age proxy is weak (see limits), so this is supporting evidence only.
- **TRACE's own branch times (t1s/t2s) were not obtained.** Zenodo stayed at HTTP 403 after the second retry (18:48 and 18:59 ET, more than 10 minutes apart). I accepted it and used no mirrors, proxies or user-agent changes.

## What Gemini suggested (1 call, gemini-4-neon, public science only) and what checked out
1. Smaller file in the Zenodo record: **checked, no.** The record lists a single file, trace_zenodo.tar.gz (1.8 GB, md5 098206d1…).
2. GitHub repos YulinZhang9806/trace and trace_paper: **checked, no tables.** trace_paper holds only code and workflow files (no releases); trace holds only a 2 MB example tree sequence (example_data/test_input.tsz). The Science page also cites two other Zenodo records (Trace_software 10.5281/zenodo.21541833 and Trace_pipeline 10.5281/zenodo.20213447). Both are code only.
3. Science / bioRxiv supplements: **checked, not per-segment.** Science "Tables S3 to S13" is a 254 KB ZIP, and bioRxiv lists only supplementary text plus tables S3 and S12 (xlsx, peaks and summaries). I did not download them. bioRxiv returned 429 earlier.
4. Lab website: no TRACE portal found.
5. Open age proxies: **GEVA** (Albers & McVean 2020, PLoS Biol 18:e3000586; https://human.genome.dating, bulk files atlas.chrN.csv.gz, CC BY 4.0) **exists and was used.** Gemini's other suggestions (Relate and tsdate 1000G ARGs, SGDP and HGDP dated trees, a SINGER release) were "unsure of the URL" and were not pursued. The private-mutation and tract-length ideas cannot give the introgression branch time here.

## Method
- Streamed all 22 GEVA bulk files in full (5.449 GB, never stored; filtered on the fly to 1-kb bins of the stage E shared-tract pieces and the control pool; 2.65M rows kept, 187 MB scratch). I kept the 1000G-panel (TGP) rows only (1.55M).
- Age = joint-clock median allele age in generations. Frequency matters a lot, so I computed a **frequency-adjusted age residual**: log10 age minus the pool median at the same concordant-pair count (nconc). Unit score = mean residual over all dated variants in the unit, shrunk toward the shared-set mean (a = 20 variants). A second score counts the excess of variants that are more than 3× older than expected for their frequency.
- Strata: bp-weighted tertiles and halves over the same 514 units. Gaps reuse the stage E matched controls and the same paired bootstrap (2,000). Sensitivity: units with ≥ 300 dated variants (old third −0.38 (−0.71 to +0.02)), and tiers M2 and M0 give the same picture.

## Check against stage D
- All-human ghost with TRACE-like calling: predicted gap about +0.8 to +1.0, positive in every stratum, so no age dependence.
- Contaminated calls: the gap should be near zero or positive in the old stratum (true ghost) and most negative in the young stratum (false calls).
- Observed: the opposite direction. The implied contamination (stage D curve, crude) is 0.64 (young), 0.70 (mid) and 0.92 (old). Both models therefore fit the data poorly on this axis.

## Limits (important)
- **The proxy is weak.** After adjusting for frequency, shared tracts are not older than the pool: residual 0.020 vs 0.013, and the fraction old for frequency 0.120 vs 0.122. The raw fraction dated at least 15,000 generations is higher (0.203 vs 0.160), mostly a frequency effect. Most variants in a unit sit on non-ghost haplotypes (typical ghost frequency about 6%), which dilutes the signal. So this is not a validated stand-in for TRACE's t2s.
- Rank correlation of the age score with the confidence scores is small (posterior −0.06, length 0.09, haplotype support 0.22).
- GEVA ages depend on genotype phasing and the clock choice; the 15,000-generation threshold is TRACE's t, in GEVA generations.
- Controls are matched on length and region properties, not on age. Control excess drifts upward in older strata (1.36 → 1.48), which accounts for part of the older-stratum gap.
- Multiple strata and matching tiers were run; none of the old-minus-young differences is significant.

## Data and files
- Streamed this addendum: 5.449 GB (stageE2/bytes_E2.log). Project total about 27.1 GB of the 30 GB cap. Zenodo contributed 0 bytes.
- Paid calls: one gemini-4-neon call (the project lead's key, public-science question, response saved at stageE2/gemini_response.json). No other paid services.
- Plot: stageE_branch_age.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*
- Scripts: stageE2/stream_geva.py, age_units.py, stageE2_age_gaps.py, plot_E2.py
- Results: stageE2/results/stageE2_age_gaps.json, stageE2_implied_contamination.json, S_units_age.tsv, geva_filtered_TGP.csv.gz (25 MB, filtered GEVA rows for the shared and pool bins)
- Deleted: stageE2/scratch (187 MB of per-chromosome filtered GEVA files, rebuildable by stream_geva.py).
- Source: Albers PK, McVean G. 2020. Dating genomic variants and shared ancestry in population-scale sequencing data. PLoS Biol 18:e3000586; human.genome.dating (CC BY 4.0).
