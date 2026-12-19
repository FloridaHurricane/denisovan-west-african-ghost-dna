# 134 mystery ("neither") deep African stretches vs 34 Denisovan-looking stretches

**Date:** 18 Dec 2026
**Status:** DONE. **Everything here is an untested hypothesis**, built from openly licensed public data with free local Python (single-threaded).

## Question
The verified 203-stretch catalog of deep, Africa-only stretches has 34 Denisovan-looking, 20 Neanderthal-looking, 15 matching both archaics, and **134 that match neither archaic** ("mystery" stretches). Do the 134 look like the same ~127,000-year mixing wave as the 34 Denisovan-looking stretches, or like a separate, older or younger ghost-group wave?

## Inputs (already on disk, no new catalog downloads)
- Catalog: `/workspace/ghost-dna/trace-zenodo/catalog203.tsv` (134 rows with cat = neither), Tier-2 depth ages from `catalog/followup/results/check3_neither_tier2.jsonl` and `catalog/results/tier2_verified.jsonl`.
- Earlier 34-stretch length results: `catalog/traits_and_two_waves/two_waves_lengths_34.tsv` and `partB_two_waves.py`.
- Maps: pyrho YRI (`catalog/followup5/maps/hg38/YRI/`) and deCODE 2019 (`catalog/followup5/maps/decode2019_recombAvg_hg38.bw`).

## Method
1. **Haplotypes:** streamed gnomAD HGDP+1KG phased haplotypes (hg38) for the catalog core +/-150 kb around each of the 134 stretches (the earlier 34-stretch analysis window was also +/-150 kb). **384.54 MB downloaded**, under the 400 MB cap.
2. **Deep vs ordinary African copies:** PCA grouping of `catalog/ape_check/groups.py` (the method used for 31 of the 34). One stretch (`chr3:145,548,000`) had no candidate group under that rule, so a documented fallback with the same PCA score was used (`fallback_groups.py`).
3. **Unbroken length:** exact copy of the primary per-SNP method in `partB_two_waves.py`: markers where the deep-copy majority letter differs from the ordinary-copy majority letter; tract = longest run of markers (gaps <= 5 kb) overlapping the core; length = first to last marker. `validate_34.py` reproduces all 34 earlier lengths exactly.
4. **Genetic length and age:** pyrho YRI cM and deCODE 2019 cM over the tract; length age = 1/(r t) with 29 years per generation, as before.
5. **Depth:** catalog Tier-2 chimp-calibrated split age between the deep copies and ordinary African copies (same quantity for both sets).
6. **Geography:** deep-copy group membership in 1000 Genomes AFR groups (YRI, ESN, GWD, MSL, LWK) and HGDP San, Mbuti, Biaka. Non-African carriers use the carrier rule of `denisovan_origin/analyze_step3_step4.py` (>= 70% match to the deep-copy letters at diagnostic sites), restricted to Africa-private diagnostic sites (deep letter in <= 1% of EUR/EAS/SAS haplotypes). The plain rule over-called non-African carriers at some mystery stretches because many of their marker letters are also common outside Africa; the earlier check (`check3b_neither_freq.jsonl`) found at most 0.15% non-African carriers.

## Main results (untested hypothesis)
- **Lengths:** median 60.3 kb (mystery) vs 59.8 kb (Denisovan-looking); Mann-Whitney p = 0.85, KS p = 0.88.
- **Length age (pyrho YRI):** median ~116,000 years vs ~127,000 years; p = 0.89 (KS p = 0.62). deCODE: ~139,000 vs ~115,000 years; p = 0.35.
- **Peaks:** 1-peak beats 2-peak for the mystery length ages (delta BIC -9.5) and for the pooled 168 (delta BIC -3.9). No sign of a second wave.
- **Overlap caveat:** 134 catalog entries collapse to 128 distinct tracts (4 clusters of touching entries: chr3 145.55/145.58 Mb, chr12 34.44/34.48/34.53 Mb, chr14 88.85/88.89/88.93 Mb, chr19 50.49/50.52 Mb). Merging them changes nothing (median length age ~114,000 years, p = 0.94).
- **Depth:** mystery stretches are somewhat deeper: median 3.40 Ma vs 2.95 Ma (Mann-Whitney p = 0.038, KS p = 0.033). 7 mystery stretches are >= 6 Ma (none of the 34). Deeper split age does not go with older length age (Spearman rho 0.13, p = 0.14).
- **Geography:** all 134 are in all 5 1000G African groups; 133/134 in at least one of San, Mbuti, Biaka (34/34); 62/134 in all three (14/34).
- **Non-Africans:** >= 2 carriers in EUR/EAS/SAS for 28/119 scoreable mystery stretches vs 5/32 Denisovan-looking (p = 0.47). 21/134 mystery stretches have marker letters that are mostly shared outside Africa (2/34; p = 0.17).
- **Bottom line:** on the mixing-wave clock the 134 look like the **same single wave** as the 34 (about 115,000-130,000 years ago). They are somewhat deeper in split age and a minority look less Africa-restricted, but nothing here shows a separate ghost-group wave.

## Files
- `mystery_134_table.tsv`: one row per mystery stretch (lengths, cM, length ages, depth, group frequencies, carriers, overlap cluster, Africa-private diagnostic counts).
- `summary_mystery_134.json`: all statistics.
- `mystery_134_vs_denisovan_34.png`: summary figure.
- Scripts: `fetch_windows_134.py`, `tractlib.py`, `validate_34.py`, `measure_134.py`, `fallback_groups.py`, `nonafrican_private.py`, `stats_mystery_134.py`, `finalize_summary.py`, `plot_mystery_134.py`. Download log: `bytes_downloaded.log`.
- Scratch (haplotype windows) deleted after the analysis.

## Sources
- gnomAD HGDP+1KG phased haplotypes v2 (GRCh38): Koenig et al. 2024, Genome Research; https://gnomad.broadinstitute.org/downloads#hgdp-1kg
- 1000 Genomes Project Consortium 2015, Nature 526:68-74.
- Bergstrom et al. 2020, Science 367:eaay5012 (HGDP).
- pyrho population recombination maps: Spence & Song 2019, Science Advances 5:eaaw9206.
- deCODE 2019 recombination map: Halldorsson et al. 2019, Science 363:eaau1043.
- Xu et al. 2017, Mol Biol Evol 34:2701 (MUC7, a deep "neither" stretch).

## Ape check on the 7 oldest mystery stretches (catalog age >= 6 Ma), 18 Dec 2026

Untested hypothesis. Same method as `catalog/ape_check/` (Ensembl EPO chimp, bonobo, gorilla, orangutan alignments; local ape divergence vs the baseline windows; outgroup polarization of the deep vs ordinary African versions at diagnostic sites), plus the UCSC segmental-duplication track.

| Stretch | Deep copy ape-like (ancestral) | Ape-calibrated age (gorilla/orangutan) | Segmental duplication | Result |
|---|---:|---:|---|---|
| chr5:99,490,000 | 50% | 4.82 Ma | none | genuine human-branch deep stretch (no gorilla alignment) |
| chr12:34,526,000 | n/a | n/a | none | cannot be ape-checked: no EPO primate alignment; pericentromeric band 12p11.1; 6.11 Ma was uncalibrated |
| chr14:88,854,000 | 46% | 5.83 Ma | none | genuine human-branch deep stretch |
| chr14:88,890,000 | 48% | 3.59 Ma | none | human-branch; catalog 6.12 Ma inflated by low local chimp divergence |
| chr18:14,036,000 | 43% | 4.44 Ma | none | genuine human-branch deep stretch |
| chr19:50,490,000 | 42% | 6.11 Ma | none | genuine human-branch deep stretch, still >= 6 Ma |
| chr21:24,032,000 | 39% | 3.69 Ma | none | human-branch; catalog 6.40 Ma inflated by low local chimp divergence |

A pre-human ape leftover would have the deep copy matching the apes at most diagnostic sites (>= 75% ape-like). None does; the deep copies are actually less ape-like than the ordinary copies. Downloaded 7.42 MB (cap 100 MB). Scratch deleted.

Files: `ape_check_7_oldest.tsv`, `ape_check_7_oldest.json`; scripts `fetch_ape7.py`, `analyze_ape7.py`; log `bytes_ape7.log`.
