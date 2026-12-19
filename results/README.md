# results/

**Untested hypothesis work.** Compact summary tables and figures. Raw genomic data and large per-replicate outputs are not stored. Files here are copies of verified outputs; the original stage folders under [`../stages/`](../stages/) keep their own copies next to the scripts that made them.

| Folder | Contents | Details |
|---|---|---|
| [`trees/`](trees/) | Rooted family trees and local-clock check for 8 Denisovan-looking stretches (18 Dec 2026) | `local_clock_and_trees_8loci.tsv`, `summary_trees_and_clock.json`, `top_hits_family_trees.png` |
| [`skeptic_checks/`](skeptic_checks/) | Super-archaic overlap, inversions, segmental duplications and genes for the 34 stretches (18 Dec 2026) | `superarchaic_inversions_genes_34.tsv`, `summary_superarchaic_checks.json`, `superarchaic_skeptic_checks.png` |
| [`simulations/`](simulations/) | Simulation summaries, including Run 1 (Cousins et al. 2025 + full gene conversion) and Runs 2-3 (Ragsdale 2023 merger + half/quarter gene conversion) | [simulations/README.md](simulations/README.md) |
| [`catalog/`](catalog/) | Genome-wide catalog of 203 deep Africa-only stretches and the 203-stretch TRACE comparison list | `catalog_full.tsv`, `catalog_summary.json`, `catalog203.tsv` |
| [`baseline_audit/`](baseline_audit/) | Dense real African baseline (chr19-22) and pipeline audit summaries | JSON summaries and `baseline_audit_summary.png` |
| [`trace_overlap/`](trace_overlap/) | TRACE Zenodo overlap with the catalog | summaries, overlap table, figure |
| [`ape_check/`](ape_check/) | Great-ape check of the 34 Denisovan-looking stretches | table, summary, figure |
| [`denisovan_origin/`](denisovan_origin/) | Four Denisovan-origin checks | tables, summaries, figures |
| [`hprc_abbababa/`](hprc_abbababa/) | Long-read inversion check, tract lengths, ABBA-BABA | see folder README |
| [`traits_and_two_waves/`](traits_and_two_waves/) | Body-trait links (VEP, GWAS, GTEx) and unbroken-length / two-waves test for the 34 (18 Dec 2026) | `summary_traits_and_two_waves.json`, tables, figure |
| [`ancient_africa_34/`](ancient_africa_34/) | Ballito Bay A, Mota and Shum Laka I10872 scored at the 34 (18 Dec 2026) | `summary_ancient_africa_34.json`, matrix, figure |
| [`x_sperm_depletion/`](x_sperm_depletion/) | X chromosome, sperm/testis genes and protein-coding gene deserts (18 Dec 2026) | summaries, `gene_overlap_203.tsv`, figure |
| [`mystery_134/`](mystery_134/) | 134 mystery stretches vs the 34, plus ape check of the 7 deepest (18 Dec 2026) | summaries, tables, figure |
| [`path1_gc_showdown/`](path1_gc_showdown/) | 2.75 Ma ghost model vs split-and-merger models under gene conversion; tuned confirmation (18 Dec 2026) | summaries, README, 2 figures |
| [`path1_length_test/`](path1_length_test/) | Path 1 stretch-length test at earlier ghost mixing times, 350-550 ka (18 Dec 2026; paper v3.5 Section 3.16) | `summary.json`, `summary.tsv`, `path1_length_test.png`, README, scripts |
| [`longread_and_freq_check/`](longread_and_freq_check/) | HPRC long-read lengths of the 34 and regional spread of the 8 stretches at 10-15% frequency (19 Dec 2026; paper v3.6 Section 3.17) | `summary.json`, TSVs, `longread_and_regional_check.png`, README, scripts |
| [`path1_recomb_check/`](path1_recomb_check/) | Path 1 recombination-rate check at a fixed 0.411 cM/Mb (19 Dec 2026; paper v3.6 Section 3.17) | `summary.json`, `summary.tsv`, `path1_recomb_check.png`, README, scripts |
| [`path1_gc_hotspot_check/`](path1_gc_hotspot_check/) | Path 1 flanking recombination maps and short-patch gene conversion (19 Dec 2026; paper v4.0 Section 3.18) | `summary.json`, `summary.tsv`, `empirical_flank_maps.json`, `path1_gc_hotspot_check.png`, README, scripts |
| [`ratio_34_20_check/`](ratio_34_20_check/) | Controls on the 34:20 Denisovan-matching vs Neanderthal-only split (19 Dec 2026; paper v4.0 Section 3.19) | `summary.json`, `summary.tsv`, per-stretch TSVs, `ratio_34_20_check.png`, README, scripts |
