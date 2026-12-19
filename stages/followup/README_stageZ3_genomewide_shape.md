# Stage Z3: genome-wide widening of the Stage U tract-shape / depth check, with Mbuti and San (chr1-17 + bridge chr21-22)

Status: **untested hypothesis work**, run 17 Dec 2026 (ET) for the project lead. Open data only, free local Python (cyvcf2 + numpy), 0 paid AI Studio calls, no cloud agents. "Ghost" means an unsampled, deeply diverged ancestral population, not a named species. Stage Y, Z1 and Z2 folders were not touched.

## Question
Stage U (chr18-22 only) found that TRACE "shared by all six groups" Ghost tracts look deeper than random stretches, and that depth rises with TRACE confidence (posterior >=0.99 about 1.69 vs <=0.97 about 1.26). Stage E found the "shortfall" of Neanderthal-shared letters is largest in the most confident shared tracts. Do those two patterns hold genome-wide, and do they hold when the DNA is compared with deep African lineages (HGDP Mbuti, San) rather than only Yoruba?

## Method (code in stageZ3/, Stage U statistic reused unchanged)
- **Regions.** 233 fetch pieces around every Yoruba (YRI) TRACE shared-set locus on chr1-17 (+/-100 kb, 225 loci, 82 Mb) and on bridge chr21-22 (7 loci), plus 116 random 1-Mb blocks (+/-100 kb flanks) spread over chr1-17 in proportion to chromosome length (only blocks with >=5 TRACE calls, away from S loci and centromeres). 349 regions, 17 main chromosomes (+2 bridge). hg38 throughout, so no liftover of tracts was needed.
- **Data.** gnomAD HGDP+1000G phased haplotypes v2 BCFs (GRCh38). Exact-byte HTTP range reads of the BGZF chunks for each region (stageL2/bcfrange.py), parsed with cyvcf2, biallelic SNVs polymorphic in the panel; each region's temporary BCF slice was deleted straight after parsing, one region at a time (2 worker processes). Panels: 1000G YRI 106 people (212 copies), HGDP **Mbuti 12 (24 copies)**, HGDP **San 6 (12 copies)**, 12 random 1000G Europeans (24 copies), 12 random 1000G East Asians (24 copies).
- **Classes (as Stage U).** S = >=50% inside the all-six-group shared set, P = inside the YRI-private set, O = other Ghost tract, N = matched random control segments (same lengths, no TRACE call on either copy of the person). TRACE calls are YRI only (TRACE was not run on Mbuti/San).
- **Statistic R (as Stage U).** Divergence inside the tract / mean of the two 100-kb flanks, deeper of the person's two copies vs 98 other YRI copies; ratio of means; block-level cluster bootstrap (1,000 draws, blocks = fetched regions).
- **New: cross-panel R.** The same called copy compared with 24 YRI copies, all Mbuti copies, all San copies, 24 European, 24 East Asian copies.
- **New: in-panel depth.** For every tract or control locus, in each panel separately (12-copy random subsets, all 12 for San): divergence of the deepest copy in the tract / its flanks ("deepest copy"), and the panel-average version. Contrast = class minus random controls. Absolute values are not comparable across panels (different sample sizes), contrasts are.
- **New: Stage E link.** The 514 Stage E units (hg19) were matched to scored S tracts (hg38 lifted to hg19 with the UCSC chain; Stage U tracts used for chr18-22). Per unit R = pooled in-tract / flank divergence. Gap = Stage E excess statistic (shared minus matched control, K=10 controls, tier M1), pooled over units and bootstrapped over units (2,000 draws), as in Stage U's unit_gap.
- **Bridge check.** chr21-22 were processed with both pipelines (this run, gnomAD; Stage U, 1000G phase 3) to check the data source does not change R.

## Counts
- Chromosomes: 17 main (chr1-17) + 2 bridge (chr21, chr22) = 19; 349 regions (233 shared-locus pieces, 116 random blocks).
- Scored records (chr1-17): **S 4,957** (post <=0.97: 2,647; 0.98: 950; >=0.99: 1,360), P 540, O 3,077, N controls 18,322 (total 26,896; duplicates from overlapping pieces removed: 54). Bridge chr21-22: S 56, O 21, N 198. Stage U (chr18-22, reused): S 230, P 234, O 614, N 2,354.
- 64% of the S tracts sit on two chromosomes (chr8 2,006; chr16 1,185), so results are also shown without them.
- Stage E units with scored carriers: 367 of 514 (339 on chr1-17).

## Results (R, 95% CI)
| class | chr1-17 (new) | chr18-22 (Stage U, 1000G) | pooled chr1-22 |
|---|---|---|---|
| S shared | **1.31** (1.25-1.43) | 1.39 (1.24-1.53) | 1.31 (1.25-1.42) |
| P YRI-private | 1.24 (1.16-1.32) | 1.32 (1.22-1.43) | 1.27 (1.20-1.33) |
| O other | 1.24 (1.20-1.30) | 1.29 (1.18-1.41) | 1.25 (1.20-1.30) |
| N random controls | 1.08 (1.06-1.11) | 1.09 (1.06-1.11) | 1.08 (1.05-1.11) |

1. **Called stretches are real structures genome-wide.** All three called classes beat random controls; S-N about +0.23. S is above N on 19 of 19 chromosomes (chr11 and chr17 only barely; chr17 has n=7 S).
2. **The confidence gradient is real but about three times gentler than chr18-22 suggested.** S by TRACE posterior (chr1-17): <=0.97 1.29 (1.22-1.43, n=2,647); 0.98 1.28 (1.23-1.40, n=950); >=0.99 **1.36** (1.30-1.50, n=1,360). High minus low = **+0.07 (0.01 to 0.14)**. Without chr8 and chr16: 1.44 / 1.44 / **1.58** (n=945/321/500), difference **+0.14 (0.05 to 0.28)**. The chr18-22 top bin (1.69, n=55, CI 1.38-1.83) is inside this range but looks like the high end of a small sample. In P+O the gradient is flat (+0.03, -0.03 to +0.09). Per chromosome (14 chromosomes with >=15 tracts in both bins) the top bin is deeper on 10, median difference +0.09. Rank correlation of per-tract R with posterior among S: rho = 0.10 (n=4,957).
3. **Rough genuine share (Stage U formula, R_false 1.18, R_ghost 1.65-2.13).** S overall about 0.14-0.28 (Stage U chr18-22: ~0.35), S at >=0.99 about 0.19-0.39 (Stage U: ~0.7), S at <=0.97 about 0.12-0.24. A smaller genuinely deep core than Stage U implied; still a mixture, not a uniform pulse.
4. **Deep African lineages behave like everyone else (cross-panel).** The same called copy compared with each panel gives S R of Yoruba 1.31, Mbuti 1.25 (1.19-1.38), San 1.25 (1.19-1.37), Europeans 1.29, East Asians 1.29, against controls 1.06-1.08. High-confidence S is the deepest in every panel (Mbuti 1.29, San 1.28, Yoruba 1.37), and high minus low is positive in every panel (Yoruba +0.08, Mbuti +0.05, San +0.04, Europeans +0.07, East Asians +0.06) but only the Yoruba, European and East Asian intervals exclude zero; the Mbuti (-0.01 to +0.13) and San (-0.03 to +0.11) intervals include it (small panels).
5. **The shared loci are deep in every population, not just Yoruba (in-panel depth).** S minus controls, deepest copy: Yoruba +0.10 (0.06-0.17), Mbuti +0.09 (0.05-0.16), San +0.09 (0.02-0.16), Europeans +0.15 (0.10-0.25), East Asians +0.14 (0.09-0.22). P+O minus controls is about zero in all five (-0.05 to +0.08). There is **no confidence gradient inside the panels** (high-confidence S is about equal to low-confidence S, e.g. San +0.10 vs +0.09). So the depth belongs to the genome location (old, deeply diverged variation present in all human groups, including Mbuti and San), not to something that only West Africans carry. That fits the definition of "shared by all" and does not point to a West-Africa-only source. It also does not tell a ghost pulse apart from ordinary deep ancestral variation or from regions that simply carry more old variation.
6. **No separate West-Africa-only deeper line.** P (1.24, n=540) is not deeper than O (1.24) and is shallower than S (1.31). Same conclusion as Stage U; the estimate for two separate ghost lines stays at about **1.5-2.5 out of 10** (unchanged, not raised).
7. **The Stage E link holds genome-wide.** Splitting the 367 units at median depth: deeper half gap **-0.51** (-0.69 to -0.30), shallower half +0.05 (-0.22 to +0.32); difference **-0.56 (-0.88 to -0.20)**. By quartile of depth: Q1 -0.14 (-0.45 to +0.23), Q2 +0.12 (-0.20 to +0.45), Q3 -0.30 (-0.58 to -0.01), Q4 **-0.63** (-0.82 to -0.38) (not perfectly monotone in Q1-Q2). Same sign and size without chr8/16 (250 units, -0.60, CI -0.92 to -0.26) and on chr1-17 only (339 units, -0.62, CI -0.94 to -0.28). Splitting on TRACE posterior instead gives -0.24 (-0.61 to +0.13), same sign but not significant. Stage U's 28-unit pointer (-0.49 vs -0.17) is now a 367-unit result.
8. **Bridge check passed.** chr21-22, gnomAD vs 1000G: S 1.38 vs 1.36, O 1.14 vs 1.17, N 1.09 vs 1.09. The data source does not change R.

## Verdict (untested hypothesis, mainstream framing)
- The Stage U picture survives going genome-wide: the called shared stretches are genuinely more divergent than random DNA, depth rises with TRACE confidence, and the Stage E shortfall of Neanderthal-shared letters sits in the deepest regions. Both patterns hold with Mbuti and San, so they are not a Yoruba-only quirk.
- But the size of the confidence effect is smaller than Stage U's chr18-22 numbers (top bin 1.36-1.58 rather than 1.69), so the "genuine deep core" is more like a fifth to a third of the high-confidence shared tracts than two thirds.
- Depth at the shared loci is present in Mbuti, San, Europeans and East Asians alike. This is what an old, deeply structured ancestral signal shared by all humans would look like; it does not need a West-Africa-only source and does not by itself separate a ghost pulse from ordinary ancient variation.

## Limits
- TRACE calls exist only for the YRI haplotypes; for Mbuti/San the data show whether the same genome locations are deep there, not whether TRACE would call them. San n=6 people (12 copies), Mbuti n=12; their intervals are wide.
- 12-copy in-panel subsamples make "deepest copy" values noisy and not comparable between panels; only the contrast with controls is used.
- gnomAD v2 is re-phased (SHAPEIT5); 2 of 108 YRI people are absent, so 106. Called haplotype is chosen by the phase-robust deeper-of-two rule.
- S counts are dominated by chr8 and chr16 (large shared loci); results with and without them are shown. P is under-sampled (540) because only S-locus windows and random blocks were fetched. Random blocks are only 116 (about 140 Mb).
- No simulations were rerun. Mixture shares reuse Stage U's simulated R_false and R_ghost values, so they are rough.
- Stage E gap units are matched to tracts by position (hg19), and depth and gap could both depend on unit length or SNP density; not checked.
- Possible CNV/mapping artifacts are not excluded (Stage T, V).

## Bytes
Total logged **1,874.82 MB = 1.875 GB** (log stageZ3/bytes_Z3.log): BCF slices 1,861.39 MB (349 regions + a 6-region chr17 test run, 50.3 MB), BCF headers 4.98 MB, CSI indexes 1.84 MB, UCSC chain 1.25 MB, HGDP metadata 0.11 MB, 1000G panel file 0.06 MB, cyvcf2 wheel 5.19 MB (counted although it came from the local pip cache). Cap 2.5 GB, so 0.63 GB headroom. Cumulative after this stage about 47.2 GB of the 75 GB cap (45.33 GB before). Scratch peak about 40 MB (cap 500 MB); scratch region slices deleted after each region; remaining scratch cleared at the end. Paid calls: 0.

## Files
stageZ3/{z3lib,prep_Z3,fetch_analyze_Z3,analyze_Z3,plot_Z3}.py, stageZ3/results/{stageZ3_results.json, stageZ3_records.npy, stageZ3_records_meta.tsv.gz}, stageZ3/run_Z3.log, stageZ3/bytes_Z3.log, stageZ3/scratch/{plan.json,groups.json}, [../figures/supporting/stageZ3_genomewide_shape.png](../figures/supporting/stageZ3_genomewide_shape.png).

## Sources
- Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874 (corrected 11 Sep 2026); TRACE tracts: Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0).
- Koenig et al. 2024, Genome Research (gnomAD HGDP+1000G phased haplotypes v2, https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/); Bergstrom et al. 2020, Science 367:eaay5012 (HGDP, metadata https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/metadata/); 1000 Genomes Project Consortium 2015, Nature 526:68-74 (sample panel integrated_call_samples_v3.20130502.ALL.panel).
- UCSC hg38ToHg19 liftOver chain (Kent et al. 2002).
- Pedersen & Quinlan 2017 / Pedersen et al. cyvcf2 (Bioinformatics 33:1867), numpy, scipy, matplotlib.
- Earlier stages: README_stageU, stageE, stageG, stageL2.
