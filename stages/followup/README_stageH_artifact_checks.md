# Stage H: artifact checks of the negative shared-tract gap (UNTESTED HYPOTHESIS)

Date: 16 Dec 2026 (ET). Real public data. All interpretation is an untested hypothesis. Advice source: neon-review/fix_the_gaps.md; every URL below was checked before use.

Baseline: 514 TRACE shared_all6 units vs K=10 matched controls (stage E design re-implemented in stageH/hlib.py; it reproduces stage E: gap **-0.23 (-0.39, -0.05)** vs -0.24).

## Data added (all open)
- 1000 Genomes phase 3 sites VCF (hg19; AC, AFR_AF, AA ancestral allele), only the 629 stage E pieces streamed by tabix: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz — 2.73 M SNPs. (1000 Genomes Project Consortium 2015, Nature 526:68.)
- Recombination: HapMap II GRCh37 PLINK maps, https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh37.map.zip (24 MB).
- Background selection B: Murphy et al. 2023 eLife 12:e76065, CADD_bestfit B-maps (hg19), https://github.com/sellalab/HumanLinkedSelectionMaps/tree/master/Bmaps (7.4 MB).
- Accessibility: 1000G 20140520 strict mask, https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/accessible_genome_masks/StrictMask/20140520.allAutosome.strict_mask.fasta.gz (38.5 MB).
- GC/CpG: hg19 sequence of the pieces from the UCSC REST API https://api.genome.ucsc.edu/getData/sequence (25.4 MB gzip, 1 request/s).
- Centromeres: UCSC hg19 cytoBand.txt.gz.
- Denisovan sharing was **not** computed: we hold no Denisovan genotypes and the download would not fit the remaining cap.

## H1. Diagnostics on existing data
**(a) Full conditional SFS (Vindija-derived, YRI) and Tajima's D.** Share of SNPs per frequency band, shared tracts ÷ controls:
1–19% 0.95 (0.86–1.04); 20–50% 1.07 (0.99–1.15); 50–80% 1.08 (0.97–1.21); **81–99% 0.90 (0.82–0.97)**. So the high-frequency deficit is paired with a borderline mid-frequency excess, the pattern the "ascertainment shifts archaic haplotypes to higher frequency" explanation predicts. Tajima's D (unconditional, 1KG AFR projected to 100): pooled D slightly less negative in shared tracts (D/√S difference CI +0.0002 to +0.0007, i.e. relatively more mid-frequency variation). The per-unit median D does not differ (-0.61 vs -0.61).

**(b) Unconditional SFS and Vindija sharing.** With no archaic filter (all derived alleles, 1KG AFR), the gap almost disappears: **-0.05 (-0.13, +0.04)**; band ratios 0.99 / 1.02 / 1.05 / 0.97, none significant. Vindija-derived alleles are **enriched** in shared tracts: per Vindija-called site ×1.32 (1.19–1.46); among YRI-polymorphic sites ×1.11 (1.01–1.25). So the depletion is specific to Vindija-derived sites, and those tracts carry more Neanderthal-shared derived alleles at intermediate frequency. That is what deep, old (ILS-like) lineages shared with Neanderthals would look like, the third explanation in fix_the_gaps.md.

**(c) Stratified gap.** Shared tracts are more diverse than their matched controls: AFR π ×1.32 (1.21–1.46), SNP density ×1.12 (1.07–1.17), singleton fraction ×0.96 (0.95–0.97). The gap depends strongly on π: **low-π third +0.71 (+0.24, +1.21), middle -0.17 (-0.37, +0.03), high-π third -0.44 (-0.68, -0.17)**. SNP density shows the same direction (high third -0.34; low -0.08). Singleton fraction and distance to centromere/telomere show no clear trend (centromere-near third -0.34, far third -0.10, CIs overlap). Dropping the top 5% π and bottom 5% SNP-density units: **-0.07 (-0.25, +0.09)**, so a minority of highly diverse tracts carries much of the signal.

## H2. Rematched controls and regression
The original controls were unbalanced on new tracks: shared tracts have lower recombination (log-rate 0.47 vs 0.61), weaker background selection (B 0.90 vs 0.84), lower GC (0.40 vs 0.45) and CpG (0.96 vs 1.34 per 100 bp). After rematching these were balanced (e.g. B 0.90 vs 0.89, GC 0.40 vs 0.41).

| controls matched on | gap (95% CI) | p |
|---|---|---|
| stage E-like 4 covariates | -0.23 (-0.39, -0.05) | 0.009 |
| recombination, B, accessibility, GC, CpG, Vindija coverage | **-0.32 (-0.51, -0.11)** | 0.004 |
| all 9 | **-0.24 (-0.39, -0.08)** | 0.005 |
| all 9 + AFR π (sensitivity; π itself reflects tract depth) | -0.16 (-0.30, 0.00) | 0.05 |

Regression of the per-unit high-frequency deficit on standardized shared-minus-control covariate differences (487 units, 168 10-Mb blocks, 1,000 block-bootstrap draws): no covariate has a CI excluding zero (recombination -0.01, B -0.03, accessibility -0.01, GC -0.10, CpG +0.06, Vindija coverage -0.09, π +0.02 with a very wide CI). The covariate-balanced intercept is -0.38 (-0.60, +0.09).

## H3. Tract depth (completed; see the H3 addendum at the end)
π from 1KG AFR in H1. d_max and human–chimp normalisation are in the addendum below.

## Verdict (untested hypothesis, plain language)
- The gap is **not** explained by recombination, background selection, accessibility, GC/CpG or Vindija coverage. It survives rematching (-0.24 to -0.32).
- It **is** tied to three things: (1) the Vindija-derived filter (unconditional gap about -0.05, not significant); (2) Vindija-derived alleles being *more* common in these tracts and sitting at middle rather than high frequency; (3) the most diverse (deepest) tracts. When π is also matched, it weakens to borderline (-0.16).
- Together with stage G (strongest in San and Mbuti) and stage F/F2 (no-ghost or false-call-heavy shared sets go negative), the simplest reading is that TRACE's shared tracts are enriched for very old lineages, some shared with Neanderthals by deep common ancestry. In those tracts the D&S statistic is pulled down by how it conditions on Vindija-derived alleles. That would be a property of the tracts and the statistic, not evidence for or against a West-African-specific ghost. It still needs the inferred-ARG simulation test (fix_the_gaps.md item 2) and a proper depth measure (H3) before anything is said to the TRACE authors.

## Bytes and cost
1KG sites stream: 0.150 GB of index-selected chunks (upper bound 0.78 GB with a 1 MB read-ahead allowance per piece; results/stageH_bytes_1kg.json). Tracks: 69.9 MB. UCSC API: 25.4 MB. **Stage H about 0.25 GB (upper bound about 0.88 GB).** Paid calls: 0.

## Files
stageH/: hlib.py, fetch_H.py, bytes_H.py, stageH1.py, tracks_H2.py, gc_H2.py, stageH2.py, plot_H.py; results/stageH1.json, stageH1_unit_tables.npz, stageH2.json, stageH2_tracks_bins.npz, stageH2_gc_cpg_bins.npz, stageH_1kg_sites.npz, stageH_bytes_1kg.json; bytes_H.log; [../figures/supporting/stageH_artifact_checks.png](../figures/supporting/stageH_artifact_checks.png). Raw track downloads were deleted after the per-bin tables were saved.


---
# H3 addendum (16 Dec 2026, ~22:32 ET): tract depth and the inferred-ARG simulation test (UNTESTED HYPOTHESIS)
Download cap raised to 40 GB by the project lead.

## H3a. Normalised tract depth in the real data
- **Haplotypes:** all biallelic SNPs of the 629 stage E pieces for the 106 1KG YRI individuals (212 haplotypes) from gnomAD HGDP+1KG phased v2 (Koenig et al. 2024; public bucket, see README_stageG). Streamed by region; 691,012 YRI-polymorphic SNPs mapped back to hg19 bins by inverting the UCSC hg19ToHg38 chain.
- **Chimp divergence:** UCSC hg19/panTro4 netted axt alignments, https://hgdownload.soe.ucsc.edu/goldenPath/hg19/vsPanTro4/axtNet/chr*.hg19.panTro4.net.axt.gz (chimp CSAC 2.1.4/panTro4; blastz + axtChain + netting; directory README checked). Streamed and parsed on the fly, nothing stored. The mean divergence over our bins is 1.52%.
- **Per window** (each shared sub-unit and each of its 10 matched controls, H2 9-covariate matching):
  - d_max = the largest pairwise difference between any two YRI haplotypes, per strict-mask-accessible bp.
  - π = the mean pairwise difference per accessible bp.
  - Both divided by local human–chimp divergence (windows with <30% aligned or accessible sequence dropped). 484 of 514 units are usable.

| measure | shared median | control median | shared / control (95% CI) | units deeper than controls |
|---|---|---|---|---|
| d_max per bp | 0.00344 | 0.00303 | 1.18 (1.14–1.23) | 65% |
| π per bp | 0.00167 | 0.00141 | 1.22 (1.18–1.27) | 71% |
| d_max / chimp divergence | 0.215 | 0.209 | **1.06 (1.02–1.10)** | 54% |
| π / chimp divergence | 0.105 | 0.097 | **1.10 (1.06–1.14)** | 59% |

About half of the raw depth excess goes away after normalising by divergence, so part of it is just locally higher mutation rate.

**Does the gap track depth?** Gap per third of units, ranked by how much deeper the tract is than its own controls (log shared/control):
- π / divergence: low **+0.27 (-0.05, +0.66)**, mid +0.14 (-0.14, +0.40), high **-0.71 (-0.88, -0.56)**.
- d_max / divergence: low -0.02 (-0.27, +0.29), mid +0.07 (-0.23, +0.35), high **-0.50 (-0.68, -0.30)**.
- Ranked by the tract's own normalised depth: π/div high third -0.49 (-0.63, -0.35) vs low +0.54; d_max/div high third -0.43 (-0.60, -0.23) vs low 0.00.
- Spearman correlation of the per-unit deficit with the depth excess: π/div ρ = -0.22 (p < 0.001), d_max/div ρ = -0.09 (p = 0.06).
- Rematching controls on normalised depth as well (on top of the 9 H2 covariates): gap **-0.245 (-0.41, -0.06)**, unchanged. But the depth rematch balanced depth only partly (π/div shared 0.105 vs control 0.094), because the control pool lacks enough equally deep windows.

**H3a verdict:** yes, the gap tracks normalised depth. The whole negative signal sits in the third of tracts that are clearly deeper than their controls; the rest are near zero or positive. This replaces the weak GEVA proxy, and the old-stratum pattern from E2 now shows up much more cleanly. Caveat: depth and the CSFS come from the same YRI haplotypes, so some shared noise is possible.

## H3b. Inferred-ARG simulation test (fix_the_gaps.md item 2)
- **Setup:**
  - tsinfer 0.5.1 + tsdate 0.2.7 (variational_gamma, mutation rate 1.25e-8) in a small venv.
  - Same demographies as stage F: C = all-human ghost 1% at 830 ka; N_base = no ghost.
  - Same samples (YRI 50, CEU 25, CHB 25 diploids + Vindija-like sample), discrete-site binary mutations.
  - 14 replicates × 16 × 5 Mb = 1.12 Gb per model; roughly 5.5 min of tsinfer and 0.8 min of tsdate per replicate.
- **Callers on the same simulated data:**
  - "true tree": the stage F/D rule (branch crossing 420 ka with span ≥ 25,000 gen, ≥ 50 kb, NEA label, shared in YRI+CEU+CHB).
  - "inferred raw": the same rule applied to the INFERRED, dated ARG.
  - "inferred spanX": the inferred ARG with runs merged across gaps ≤ 20 kb (a crude stand-in for TRACE's HMM smoothing), at span thresholds 25k, 40k, 60k and 90k gen.
- **Statistic:** with the archaic filter (Vindija-derived, LIT errors, as in the real data) and without it (all derived alleles, E0).
- **Bootstrap:** over replicates.

| caller | C: % shared | C: gap with filter | C: gap without filter | N_base: % shared | N_base: gap with filter | N_base: gap without filter | C: precision vs true calls |
|---|---|---|---|---|---|---|---|
| true tree | 1.74% | **+1.13 (+0.72, +1.67)** | +0.33 (+0.17, +0.51) | 0.08% | -0.26 (-0.88, +0.54) | -0.11 (-0.31, +0.12) | – |
| inferred raw | 0.24% | +3.51 (+1.82, +5.78) | +0.97 | 0.02% (71% of reps empty) | n/a (4 units) | n/a | 0.70 |
| inferred span25k | 49% | -1.12 (-1.26, -0.99) | -0.53 | 48% | -0.45 | -0.30 | 0.03 |
| inferred span40k | 20% | -0.76 (-0.82, -0.70) | -0.38 | 18% | -0.42 | -0.27 | 0.07 |
| inferred span60k | 4.8% | -0.68 (-0.77, -0.58) | -0.33 | 4.5% | -0.41 | -0.24 | 0.16 |
| **inferred span90k** | **0.62%** | **-0.56 (-0.82, -0.22)** | **-0.31 (-0.41, -0.19)** | **0.47%** | **-0.57 (-0.78, -0.34)** | -0.38 (-0.48, -0.27) | 0.24 |
| *observed* | *0.86%* | *-0.24 (-0.40, -0.05)* | *-0.05 (-0.13, +0.04)* | | | | |

Raw inferred calls are too fragmented for the ≥ 50 kb rule: dated branch lengths jump between neighbouring inferred trees, so runs break. Once runs are smoothed, the inferred caller over-calls. At the threshold that gives a realistic shared fraction (span90k, 0.5–0.6% of the genome), **both the real-ghost model and the no-ghost model give a negative gap (-0.56 and -0.57)**. Only 24% of C's inferred shared calls overlap the true-tree calls, and the true ghost tracts themselves still have gap +1.6.

**H3b verdict:** ARG inference + depth calling + the archaic-filtered statistic **can produce a negative gap at a realistic shared fraction even when a real all-human ghost is present**. In this test the negative gap is not evidence against an all-human ghost, nor for a West-African ghost; it is what this pipeline returns for "deep-looking" inferred tracts either way. One mismatch with H1: in the simulations the gap is also negative **without** the archaic filter (-0.31 to -0.38), while in the real data the unfiltered gap is about -0.05. So the simple inference artifact explains the sign and size of the filtered gap but not why the real signal is concentrated in Vindija-derived sites (stage H1b: those sites are enriched ×1.3 in shared tracts).

**Caveats:**
- tsinfer/tsdate plus gap-merging is not TRACE's own ARG engine or HMM. The threshold sweep shows how strongly results depend on calibration.
- Only 14 replicates per model, and only the C and N_base models.
- The NEA label uses true Neanderthal tracts.
- The YRI sample (100 haplotypes) is smaller than real TRACE inputs.

## Combined H verdict (untested hypothesis, plain language)
The negative gap behaves like a property of "deep-looking" tracts picked out by an inferred-genealogy caller:
- it lives in the tracts deepest relative to their controls (H3a), is not YRI-specific (G), and survives covariate matching (H2);
- an inferred-ARG pipeline makes it appear even when a real all-human ghost is present (H3b).

What remains unexplained is why, in real data, it is confined to Vindija-derived sites (H1b). That is the one piece pointing at something specific to Neanderthal-shared deep ancestry rather than pure inference noise. Next step (queued): rerun H3b with a Vindija-sharing-based NEA label and more reps, and check filtered vs unfiltered statistics against the real H1b pattern.

## H3 bytes and cost
- Chimp axtNet stream: **1.348 GB** (exact byte count from the HTTP streams; bytes_H.log).
- Haplotype stream: **0.829 GB** of index-selected chunks (upper bound 1.45 GB; results/stageH3_bytes_haps.json).
- Panel and chain: <1 MB.
- **H3 total about 2.18 GB (upper bound 2.80 GB).** Project running total about **30.4 GB (upper bound about 32.7 GB) of the 40 GB cap**.
- Paid calls: 0 (project total still 2).

## H3 files
- stageH/ scripts: chimp_H3.py, hap_H3.py, bytes_H3.py, stageH3.py, argsim.py, analyze_argsim.py, plot_H3.py
- stageH/results/: stageH3.json, stageH3_unit_depth.npz, stageH3_chimp_bins.npz, stageH3_argsim.json, stageH3_bytes_haps.json
- [../figures/supporting/stageH3_depth_and_argsim.png](../figures/supporting/stageH3_depth_and_argsim.png)

Scratch (venv2, haplotype npz, inferred-ARG replicates) was deleted after the results were saved.


---
# H4 addendum (17 Dec 2026, ~00:45 ET): inferred-ARG sims with an explicit Neanderthal lineage (UNTESTED HYPOTHESIS)
**Question.** Why does the real gap appear only with the Neanderthal-allele filter (-0.24 filtered vs -0.05 unfiltered; filter effect about -0.19), when the H3 inferred-ARG sims were negative even unfiltered (-0.31 to -0.38)?

**What changed from H3** (followup/stageH/argsim4.py):
1. **Vindija in the inference.** The Vindija-like Neanderthal sample (2 haplotypes) is now part of the tsinfer/tsdate input. It enters as time 0, because tsinfer 0.5.1 needs site times for ancient samples; that is 1,724 gen early, small next to the label thresholds. H3 had inferred the ARG from modern humans only.
2. **NEA tracts labelled from the genealogy, as a real pipeline must.** A haplotype segment is labelled NEA if it coalesces with a Vindija haplotype more recently than 6k, 9k, 12k or 17k generations in the (inferred, dated) tree; the human–Neanderthal split in these models is 18,966 gen. The simulator's true introgression record ("tl", as in H3) is kept for comparison.
3. **More of everything.** 20 reps × 80 Mb per model (1.6 Gb each); three models; span thresholds 40k, 60k, 90k, 120k and 150k gen after merging gaps ≤ 20 kb, plus the raw inferred caller and the true-tree caller.
   - **N_base:** no ghost.
   - **C:** all-human ghost, 1% at 830 ka.
   - **A1:** Ragsdale et al. 2023 structured-stem merger model (Ragsdale et al. 2023, Nature 617:755; demes file from their repo, as in stage F; it already has its own Neanderthal/Vindija lineage).

The statistic, matching, LIT error model and bootstrap over replicates are unchanged from H3 (analyze_argsim4.py).

**Label quality on inferred trees.** The Vindija-sharing label over-labels. Precision against the true introgression record is 0.46–0.53 at 6k gen and 0.10–0.12 at 17k gen; recall is 0.67–0.93. Even so, the label choice barely moves the gaps (≤ 0.07 at span60k), because few called deep segments are ≥50% NEA-labelled. v6 is used as the main label below.

**Results** (gap with 95% CI; filtered = Vindija-derived sites, LIT errors; unfiltered = all derived sites; filter effect = filtered − unfiltered, LIT):

| model | caller | % shared | gap with filter | gap without filter | filter effect | Vindija-derived share, shared vs control |
|---|---|---|---|---|---|---|
| N_base | span60k | 2.2% | -0.31 (-0.38, -0.24) | -0.14 (-0.18, -0.09) | -0.16 (-0.22, -0.10) | ×1.12 |
| N_base | **span90k** | 0.25% | **-0.31 (-0.56, -0.07)** | **-0.09 (-0.23, +0.10)** | -0.21 (-0.43, 0.00) | ×1.18 |
| C | span60k | 2.9% | -0.40 (-0.53, -0.27) | -0.17 (-0.23, -0.12) | -0.21 (-0.30, -0.12) | ×1.10 |
| C | span90k | 0.29% | -0.03 (-0.26, +0.23) | -0.02 (-0.17, +0.16) | 0.00 (-0.17, +0.16) | ×1.10 |
| C | true tree | 2.0% | +1.10 (+0.81, +1.42) | +0.38 | +0.70 | ×0.97 |
| A1 stem | span60k | 2.0% | **-0.19 (-0.27, -0.09)** | **-0.07 (-0.11, -0.04)** | -0.10 (-0.16, -0.03) | ×1.07 |
| A1 stem | span90k | 0.08% | -0.27 (-0.49, -0.04) | -0.12 (-0.20, -0.04) | -0.14 (-0.33, +0.08) | ×1.00 |
| *observed* | | *0.86%* | *-0.24 (-0.40, -0.05)* | *-0.05 (-0.13, +0.04)* | *about -0.19* | *×1.11 (1.01–1.25)* |

**Threshold sensitivity (important):**
- **Raw inferred caller** (0.06–0.5% shared): all three models give positive gaps (+0.6 to +1.8).
- **span40k** (16–24% shared, unrealistic): all negative; filtered -0.35 to -0.72, unfiltered -0.15 to -0.35.
- **span60k to span90k**, which brackets the observed 0.86% (including Vindija in inference makes the inferred trees deeper-looking, so the realistic threshold moved from span90k in H3 to between 60k and 90k here):
  - N_base and A1 are stable: filtered about -0.2 to -0.3, unfiltered about -0.07 to -0.14.
  - C flips from -0.40/-0.17 at span60k to about 0 at span90k, as the caller starts to recover the real ghost tracts (precision against true-tree calls rises from 0.23 to 0.34).
- **span ≥120k:** too few units (≤12) to say anything.

**H4 verdict (untested hypothesis).** Once the Neanderthal genome is part of the genealogy inference, the H3 mismatch largely goes away.
- At realistic shared fractions, the no-ghost model and the Ragsdale structured-stem model reproduce the real pattern: a clearly negative gap only with the Neanderthal-allele filter, an unfiltered gap near zero, a filter effect of about -0.1 to -0.2, and a mild Vindija-derived enrichment in shared tracts (×1.0–1.2 vs real ×1.11).
- The H3 "negative even unfiltered" result was mostly a side effect of leaving the archaic genome out of the inference.
- The all-human-ghost model C matches at span60k but loses the signal at span90k, so it fits less robustly. It is not excluded: CIs overlap and only one ghost setting was tested.

Plain reading: a pipeline artifact (inferred deep tracts + Neanderthal-conditioned statistic) without any ghost, or with only structured-stem ancestry, is enough to explain the observed real-data pattern. That makes the negative gap weak evidence about ghost ancestry either way.

**Caveats:**
- tsinfer/tsdate plus gap-merging is not TRACE's engine.
- Vindija is treated as modern-time in inference.
- The Vindija-sharing label is crude and over-labels.
- Twenty reps per model.
- Only one ghost parameter set (C) and one stem model (A1).
- The observed shared fraction falls between two thresholds, so its exact value is interpolated.

**Bytes / cost / compute:**
- **Bytes:** 0 GB of data. About 0.1 GB of Python packages (msprime, tsinfer, tsdate) were re-installed into a scratch venv. Running total about 30.5 GB (upper bound about 32.8 GB) of 40.
- **Paid calls:** 0 (project total 2).
- **Compute:** about 95 min on 7 cores. Peak RAM was about 14 GB (7 workers at about 2 GB each), above the 8 GB guideline. Next time use 3–4 workers.
- **Lost rep:** one A1 rep was lost when its worker died and was rerun alone.

**Files:**
- stageH/: argsim4.py, analyze_argsim4.py, plot_H4.py
- stageH/results/stageH4_argsim.json
- [../figures/main/stageH4_neanderthal_label.png](../figures/main/stageH4_neanderthal_label.png)

Scratch (venv2, argreps4, logs) was deleted after saving.
