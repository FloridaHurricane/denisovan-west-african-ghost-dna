# Chart Curation Catalog

This repository's charts were sorted into **MAIN**, **SUPPORTING**, and **OUTDATED** categories using an AI population-genetics reviewer (Google Gemini `gemini-4-neon`) and checked by the project. All results documented in these figures remain **untested hypotheses**.

- **MAIN (10):** Core story figures kept in [figures/main/](figures/main/).
- **SUPPORTING (19):** Methods, controls, and secondary context kept in [figures/supporting/](figures/supporting/).
- **OUTDATED (14):** Superseded or inconclusive charts removed from the repository (originals remain archived off-repo).

## MAIN Figures (`figures/main/`)

| Figure | Stage | Reason | Caption |
|---|---|---|---|
| [stageH4_neanderthal_label.png](figures/main/stageH4_neanderthal_label.png) | Stage H4 | Final resolution showing inferred-ARG calling and the archaic filter explain the Stage B-H gap. | Inferred-ARG simulations show that the negative shared-tract gap arises from caller labeling and the archaic filter rather than a West-Africa-only ghost pulse. |
| [stageQ2_paired.png](figures/main/stageQ2_paired.png) | Stage Q2 | Key pivot revealing ~10 discordant driver windows carry the excess, launching the chr10 investigation. | Paired per-window robustness shows the Vindija-minus-Denisova excess is driven by ~10 outlier windows rather than a genome-wide signal. |
| [stageT_chr10_locus.png](figures/main/stageT_chr10_locus.png) | Stage T | Core discovery chart characterizing the 34.3-kb Africa-only chr10 block D haplotype (~13% AFR, 0% OOA) and its close match to the Altai Denisovan. | Discovery of chr10 block D, a 34.3-kb Africa-only haplotype (~13% in Africans, 0% outside Africa) that closely matches the Altai Denisovan while Neanderthals carry the ordinary version. |
| [stageX_30x_depth.png](figures/main/stageX_30x_depth.png) | Stage X | Key technical validation control using 30x NYGC read-level depth, mapping quality, allele balance, and SV checks to confirm chr10 block D is a real DNA sequence (moved to MAIN by project decision). | A 30x high-coverage read-level check confirming that chr10 block D is real and not an error. |
| [stageZ1_ancient_africa.png](figures/main/stageZ1_ancient_africa.png) | Stage Z1 | Key ancient-DNA result showing the ~1,900-year-old Ballito Bay genome from South Africa carried two copies of block D, ruling out a recent arrival into Africa. | Ancient DNA from ~1,900-year-old Ballito Bay (South Africa) carries two copies of chr10 block D, showing the haplotype has been present in Africa for millennia. |
| [stageZ4_direction_tree.png](figures/main/stageZ4_direction_tree.png) | Stage Z4 | Key phylogenetic and molecular-clock result establishing the rooted tree topology at chr10 block D and ruling out modern-human-to-Denisovan transfer or recent Papuan-like introgression. | Rooted local trees and unbiased molecular-clock dating show African block D and Altai Denisovan form an ancient deep clade (~1.3-2.4 Ma divergence), ruling out recent introgression or modern-to-Denisovan transfer. |
| [stageZ5_genomewide_count.png](figures/main/stageZ5_genomewide_count.png) | Stage Z5 | Centerpiece tiebreaker result comparing the observed genome-wide count of Africa-only Denisovan-like stretches (~0-25) against Stage Z2 expectations, favoring ancient ILS over a 1% ghost-cousin mixing event. | Genome-wide scan finds ~0-25 Africa-only Denisovan-like stretches, matching expectations for ancient incomplete lineage sorting (5-30) rather than a 1% ghost-cousin mixing event (200-800). |
| [stageZ6_population_B.png](figures/main/stageZ6_population_B.png) | Stage Z6 | Key deep-branch and Population B check showing ordinary Africans sit with Neanderthals (27/28 shared derived alleles) while African block D + Altai Denisovan sit on an ultra-deep ~4-5 Ma branch. | At chr10 block D, ordinary African haplotypes cluster normally with Neanderthals, whereas African block D and the Altai Denisovan share an ultra-deep ~4-5 Ma branch. |
| [stageZ8_candidates.png](figures/main/stageZ8_candidates.png) | Stage Z8 | Key candidate-region test validating the pipeline with MUC7 and discovering KCNIP4 as a Neanderthal-matching mirror image (~9% AFR, 0% OOA), reinforcing the ancient shared-trunk leftover hypothesis. | Candidate-region check finds 0/11 suggested loci match chr10 block D, confirms the MUC7 positive control, and identifies KCNIP4 as a Neanderthal-matching mirror image supporting ancient shared-trunk leftovers. |

| [catalog_genomewide_deep_stretches.png](figures/main/catalog_genomewide_deep_stretches.png) | Genome-Wide Catalog | Comprehensive 22-autosome verified catalog placing chr10 block D and KCNIP4 in genome-wide context and supporting ancient-leftover predictions over 1% mixing. | Verified 22-autosome catalog of deep Africa-only archaic-matching stretches (34 Denisovan-only, 20 Neanderthal-only, 15 both), fitting ancient-leftover expectations rather than 1% Denisovan mixing. |

## SUPPORTING Figures (`figures/supporting/`)

| Figure | Stage | Reason |
|---|---|---|
| [step0_csfs_error_fits.png](figures/supporting/step0_csfs_error_fits.png) | Stage A (Step 0) | Useful early methodological context showing D&S cSFS models blur under realistic error rates. |
| [stageB_shared_tract_audit.png](figures/supporting/stageB_shared_tract_audit.png) | Stage B | Documents the original negative shared-tract gap that motivated Stages C through H4. |
| [stageE_confidence_strata.png](figures/supporting/stageE_confidence_strata.png) | Stage E | Useful control showing the negative gap persists and strengthens in high-confidence TRACE calls. |
| [stageG_san_mbuti.png](figures/supporting/stageG_san_mbuti.png) | Stage G | Valid population check showing the shared-tract gap is not YRI-specific and strongest in San/Mbuti. |
| [stageH_artifact_checks.png](figures/supporting/stageH_artifact_checks.png) | Stage H | Rules out recombination, BGS, GC/CpG, and coverage artifacts while linking the gap to the Vindija filter. |
| [stageH3_depth_and_argsim.png](figures/supporting/stageH3_depth_and_argsim.png) | Stage H3 | Shows tract depth distribution and initial inferred-ARG simulations refined in Stage H4. |
| [stageJ_hmmix.png](figures/supporting/stageJ_hmmix.png) | Stage J | Standalone independent-caller cross-check using hmmix on 20 YRI genomes. |
| [stageK_denisova.png](figures/supporting/stageK_denisova.png) | Stage K | First discovery of the Vindija-minus-Denisova polarity excess in Africa-private deep windows. |
| [stageK2_fullgap.png](figures/supporting/stageK2_fullgap.png) | Stage K2 | Re-computes the shared-tract gap with expanded Denisova- and Vindija-matched control pieces. |
| [stageL2_polarity.png](figures/supporting/stageL2_polarity.png) | Stage L2 | San+Mbuti branch-polarity comparison using both Denisovan and Vindija references. |
| [stageN_altai.png](figures/supporting/stageN_altai.png) | Stage N | Confirms Altai Neanderthal replicates the Vindija polarity pattern across Yoruba and San+Mbuti. |
| [stageR_drivers.png](figures/supporting/stageR_drivers.png) | Stage R | Annotates the 17 Q2 driver windows and highlights the chr10:66.4-66.6 Mb cluster. |
| [stageS_den_background.png](figures/supporting/stageS_den_background.png) | Stage S | Shows how TRACE labels Africa-private driver windows as Denisovan-like versus genomic background. |
| [stageV_chr10_sv.png](figures/supporting/stageV_chr10_sv.png) | Stage V | Useful technical validation control ruling out common 1000 Genomes structural variants as the cause of the chr10 block D signal, complementing Stage X. |
| [stageW_betascan.png](figures/supporting/stageW_betascan.png) | Stage W | Important selection control testing whether balancing selection (BetaScan) explains chr10 block D or the Africa-private driver windows. |
| [stageY_papuan_and_scan.png](figures/supporting/stageY_papuan_and_scan.png) | Stage Y | Provides useful worldwide HGDP population context confirming 0% block D in Papuans and non-African-admixed groups, though its initial analytical ILS math and scan are superseded by Stages Z2 and Z5. |
| [stageZ2_luck_sim.png](figures/supporting/stageZ2_luck_sim.png) | Stage Z2 | Essential msprime simulation setup establishing the expected genome-wide counts for ILS (5-30) versus 1% ghost-cousin mixing (200-800) used in the Stage Z5 tiebreaker. |
| [stageZ3_genomewide_shape.png](figures/supporting/stageZ3_genomewide_shape.png) | Stage Z3 | Supersedes Stage U and provides useful secondary context on TRACE shared-all-human Ghost calls across the genome (showing 64% of S tracts sit on chr8 and chr16). |

| [stageZ9_loose_ends.png](figures/supporting/stageZ9_loose_ends.png) | Stage Z9 | Strong validation follow-up confirming chr10 block D's extreme depth (#2/363 random windows), ~7,800-year ancient African presence (4 new carriers), and absence in Chagyrskaya Neanderthal. |

| [stageZ10_closing_checks.png](figures/supporting/stageZ10_closing_checks.png) | Stage Z10 | Strong closing validation control ruling out inversions, segmental duplications, elevated mutation rates, and recombination or balancing-selection artifacts at chr10 block D. |
| [stageZ11_reviewer_sims.png](figures/supporting/stageZ11_reviewer_sims.png) | Stage Z11 | Important reviewer-requested empirical recombination-map and pulse-grid simulation study testing sensitivity of Stage Z2/Z5 ILS versus ghost-pulse expectations. |
| [stageZ12_flanks_assemblies.png](figures/supporting/stageZ12_flanks_assemblies.png) | Stage Z12 | Strong closing validation using Middle Eastern ±500 kb flanks, HPRC Release 2 / HGSVC3 long-read assemblies (23 unique D haplotypes), and Huerta-Sánchez (2014) analytical ILS survival curves. |

## OUTDATED Figures (Removed from Repository)

| Figure | Stage | Reason |
|---|---|---|
| `step2_tract_lengths.png` | Stage A (Step 2) | Early tract-length check superseded by Stage U and Z3 genome-wide tract-shape analyses. |
| `stageC_2d_csfs.png` | Stage C | Inconclusive early 2D-SFS test where all models misfit; superseded by direct tract analyses. |
| `stageD_ascertainment_ruleout.png` | Stage D | Early ascertainment check superseded by inferred-ARG simulations in Stages H3 and H4. |
| `stageE_branch_age.png` | Stage E | Exploratory branch-age stratification superseded by inferred-ARG explanations in Stages H3, H4, and Z3. |
| `stageF_model_fit.png` | Stage F | Early true-tree msprime fit extended by F2 and superseded by inferred-ARG simulations in H3/H4. |
| `stageF2_two_source.png` | Stage F2 | True-tree mixture model superseded by H3/H4 showing inferred-ARG calling itself creates the gap. |
| `stageI_polarity.png` | Stage I | Early Vindija-only polarity test extended by Denisovan comparison in Stage K and localized in Q2. |
| `stageL_polarity.png` | Stage L | Vindija-only San+Mbuti polarity test directly extended by Stage L2 with Denisovan comparison. |
| `stageM_geneflow.png` | Stage M | Early gene-flow simulation folded into Stage P and mooted once Q2 localized the excess. |
| `stageO_denisova_sim.png` | Stage O | Denisovan-only simulation folded into Stage P and mooted once Q2 localized the excess. |
| `stageP_combined.png` | Stage P | Genome-wide demographic grid mooted once Q2 showed ~10 outlier windows drove the excess. |
| `stageQ_robustness.png` | Stage Q | Unpaired robustness check directly superseded and corrected by the paired test in Stage Q2. |
| `stageU_tract_shape.png` | Stage U | Superseded by Stage Z3, which widened this TRACE shared-tract shape and depth analysis from chr18-22 in YRI to the full genome plus Mbuti and San. |
| `stageY2_13loci_baseline.png` | Stage Y2 | Largely superseded by the systematic whole-genome scan in Stage Z5 and the rooted phylogenetic trees in Stage Z4. |

## Added after AI curation (not yet AI-curated)

| Figure | Stage | Reason | Caption |
|---|---|---|---|
| [catalog_followup_checks.png](figures/supporting/catalog_followup_checks.png) | Catalog follow-up | Summary of the follow-up checks; placed in supporting without AI curation because this stage allowed no AI Studio calls. | Follow-up checks on the genome-wide catalog: no carrier-only inversions in long-read assemblies, a shared-ancestry simulation that does not reproduce the 34:20 Denisovan lean, 'neither' stretches spread across African groups, and Tajima's D around chr10 block D. |
| [followup2_blockD_extreme_tail.png](figures/supporting/followup2_blockD_extreme_tail.png) | Follow-up 2 | Tests of two explanations for chr10 block D's extreme divergence; placed in supporting without AI curation because this stage allowed no AI Studio calls. | Ghost-group models can reach block D's divergence but mostly match both archaics, Ragsdale 2023 and Cousins et al. 2025 models do not produce Denisovan-type block-D-like stretches, and block D's ape divergence is not raised. |
| [followup3_round2.png](figures/supporting/followup3_round2.png) | Follow-up 3 | Round 2 of the block D extreme-tail tests (ghost into both lines, low-mixing ghost scan, Cousins et al. 2025 with 450 runs); placed in supporting without AI curation because this stage allowed no AI Studio calls. | Ghost groups feeding both the Denisovan line and Africans can make Denisovan-looking block-D-level stretches but far too many deep stretches overall; no model fits block D and the genome-wide counts together. |
| [part4_low_recombination.png](figures/supporting/part4_low_recombination.png) | Follow-up 3, part 4 | Block D extreme-tail tests at 0.05 and 0 cM/Mb, 3 Gb per model; placed in supporting without AI curation because this stage allowed no AI Studio calls. | At low recombination the Ragsdale merger and Cousins et al. 2025 models do reach block D's divergence and make Denisovan-looking stretches, but they predict far more deep stretches of every kind than the real catalog. |
| [part6_summary.png](figures/supporting/part6_summary.png) | Follow-up 5, part 6 | Finer real-map simulations for the chr10 block D extreme-tail test, with the type-metric fix and gene conversion; placed in supporting without AI curation, following the recent follow-up charts. | Part 6: without gene conversion the Ragsdale 2023 merger and Cousins et al. 2025 models make about as many extreme Denisovan-looking stretches as real data but far more deep stretches overall; with gene conversion the Ragsdale merger's extreme tail collapses. Origin of block D unresolved. |
