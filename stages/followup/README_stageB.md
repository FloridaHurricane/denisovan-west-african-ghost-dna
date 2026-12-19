# Stage B: TRACE all-human ("shared") ghost tracts vs matched controls (16 Dec 2026, ET)

**UNTESTED HYPOTHESIS work. Nothing here is a finding.** This is a spectrum-shape proxy on streamed subsets, not a reanalysis by TRACE's or D&S's authors.

## Question
Checkpoint 4 found that the Yoruba (YRI) high-frequency excess (the "ghost-like" U-shape of D&S 2020) is lower inside TRACE's all-human ghost tracts (1.18) than elsewhere. Is that because those regions are unusual (recombination, mappability, diversity / genealogy quality, archaic-sharing density), or does it survive matching on those properties?

## Verdict: the depletion SURVIVES matching (it is not explained by the region properties we measured)
- TRACE all-human tracts (514 segments, 24.8 Mb, hg19): YRI excess **1.18** (95% CI 1.03-1.35).
- Matched controls (10 per tract, same length, from 60 Mb of random genome windows plus 42 Mb of flanks):

| Control set | Control excess (95% CI) | Shared minus control (95% CI) | p (two-sided) | Same with 3 controls per tract |
|---|---|---|---|---|
| Length only, genome-wide (unmatched reference) | 1.40 (1.34-1.46) | -0.22 (-0.38 to -0.04) | 0.015 | -0.20 (-0.37 to -0.02) |
| **Length + recombination + mappability + genealogy-quality proxies** | **1.39 (1.34-1.45)** | **-0.21 (-0.37 to -0.04)** | **0.016** | -0.19 (-0.36 to -0.01) |
| ... + Vindija-sharing density | 1.41 (1.36-1.46) | -0.23 (-0.38 to -0.07) | 0.010 | -0.26 (-0.42 to -0.09) |
| Local flanks (+-50 kb), length only | 1.47 (1.43-1.50) | -0.29 (-0.45 to -0.12) | 0.001 | -0.30 (-0.46 to -0.13) |
| Local flanks + covariates | 1.45 (1.41-1.48) | -0.27 (-0.42 to -0.10) | 0.002 | -0.28 (-0.44 to -0.10) |
- Covariate balance after matching is good: standardized differences 0.01-0.21 on every covariate (table in results/stageB_real.json).
- High-confidence ancestral alleles only: the same, -0.14 to -0.28. One of the ten intervals touches zero (covariate match with 3 controls: -0.14, CI -0.29 to +0.02).
- **What the simulations predict** (msprime, 60 replicates of 80 Mb each, TRACE-like "shared" definition): if TRACE's all-human ghost were behind the West African signal, the excess **inside** shared tracts should be **higher by +1.2 to +1.8**. This holds for every all-human model (split 625 or 830 ka, 0.5-1%, with or without an extra West-African pulse) and is **identical with zero error and with 1% / 0.6% error** (for example A 830 ka 1%: +1.53 with no error, +1.50 with error). The observed matched contrast is **-0.21**, the opposite sign.
- Region properties do matter in general: in the control pool, the excess falls steadily with YRI diversity (1.85 in the lowest fifth to 1.05 in the highest) and with Vindija-sharing density (1.63 to 1.19), and is low in poorly mappable and very-low-recombination bins. But matching the shared tracts on those properties leaves the gap in place.

**Plain reading:** the low ghost-like signal inside TRACE's all-human tracts is not a recombination, mappability or diversity artefact, as far as these proxies can tell. Those tracts behave unlike simulated shared-ghost tracts, which should show a stronger signal. That pushes against "the West African ghost signal is just TRACE's all-human ghost", but it does not prove a second group. Possible explanations, all untested: TRACE's shared calls include non-ghost regions (deep coalescence or balancing selection that our proxies miss); TRACE assigns ghost labels by a different mechanism (branch shape in the genealogy) than the allele-frequency signal measures; or our simple models are wrong. The new baseline from stage A still holds: no clear winner under realistic error.

## Method
1. **Data streamed:** 1000 Genomes phase 3 v5b genotypes (hg19; YRI counts, GBR and CHB per individual for stage C) and Vindija33.19 snpAD mq25/mapab100 genotypes. These were range-fetched with tabix indexes and parsed on the fly; only Vindija-derived SNPs plus 10-kb covariate counts were kept (4.7 MB). Regions: the 514 TRACE shared segments (lifted to hg19 in checkpoint 4), +-50 kb flanks (42.3 Mb) and 240 random 250-kb windows (60 Mb; checkpoint 2 random set, seed 20261216, none touching the segments or flanks). 631 pieces in total.
2. **Statistic:** as in checkpoints 2-4. The YRI CSFS of Vindija-derived alleles (weights 1 / 0.5), hypergeometric projection from 216 to 100 chromosomes, and excess = mean of >80% bins / mean of 20-80% bins.
3. **Covariates (10-kb bins):** recombination rate (HapMap II GRCh37 map, Beagle plink release); mappability = Vindija mq25/mapab100-callable fraction; genealogy-quality proxies = 1000G SNP density and YRI-polymorphic SNPs per callable kb (SINGER-style genealogies are resolved by mutations, so more segregating sites means better-resolved trees); and, in a separate tier, Vindija-derived SNPs per callable kb (archaic-sharing / deep coalescence, which may absorb real signal). Each shared segment is a run of 10-kb bins. Controls are runs of the same number of bins from the pool, chosen by nearest standardized distance on the covariates (10 per segment, or 3). Pool bins within 10 kb of any shared segment were excluded.
4. **Uncertainty:** 2,000 paired bootstraps over shared segments, each resampled with its own controls.
5. **Simulations:** checkpoint-4 sim_masked.py (Gravel 2011 OOA + Neanderthal background; ghost lineages tagged through migration records; "shared" = ghost ancestry in YRI, CEU and CHB). Seven models, 60 replicates each. Errors were applied analytically to the inside and outside tables (polarity flip 1%, archaic allele error 0.6%), as in stage A.

## Limits
- Genealogy quality is a proxy. TRACE's own posterior and branch-time columns were not used: re-streaming the 1.76 GB TRACE tarball would have pushed stage C over budget, and matching on observed covariates already covers the main region axes. So "TRACE calls these tracts differently" is not tested directly.
- Covariates are measured on the same data, and controls come from 102 Mb (3.5% of the genome).
- Power: about 190 informative sites per middle bin in the shared set.
- No chrX.
- The simulations use one demographic background and uniform recombination.

## Files
stageB/: build_BC.py, bclib.py, fetch_BC.py (shared B+C streaming with a hard byte stop), stageB_real.py, stageB_sim.py, sim_masked.py, run_simmasked.py, plot_B.py. Results: results/stageB_real.json, stageB_real_K3.json, stageB_sim.json, S_spectrum.npy and ctrl_spectrum_*.npy. Logs: bytes_BC.log, fetch_BC.log, simmasked.log. Plot: [../figures/supporting/stageB_shared_tract_audit.png](../figures/supporting/stageB_shared_tract_audit.png).

## Data streamed (B and C share it)
4.008 GB in total for B+C (limit 4.8 GB). This includes 0.025 GB of maps, chain and panel files and tabix indexes. Project total: about 18.7 GB of the 20 GB cap.

## Sources
- Zhang Y, Biddanda A, Johnson N, O'Dushlaine C, Moorjani P. 2026. TRACE. Science 393:eaef8874. doi:10.1126/science.aef8874; data Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0).
- Durvasula A, Sankararaman S. 2020. Sci. Adv. 6:eaax5097. doi:10.1126/sciadv.aax5097 (CC BY-NC 4.0).
- 1000 Genomes Project Consortium. 2015. Nature 526:68-74 (phase 3, open access).
- Prüfer K, et al. 2017. Science 358:655 (Vindija33.19 genotypes, cdna.eva.mpg.de).
- International HapMap Consortium. 2007. Nature 449:851 (HapMap II genetic map; Beagle GRCh37 plink release, bochet.gcc.biostat.washington.edu/beagle/genetic_maps).
- UCSC hg38ToHg19 liftOver chain (Kent et al. 2002, Genome Res 12:996).
- Gravel S, et al. 2011. PNAS 108:11983.
- Baumdicker F, et al. 2022. Genetics 220:iyab229 (msprime).
