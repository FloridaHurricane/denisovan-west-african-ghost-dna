# Stage Z1: ancient African DNA time-machine test for the chr10 D stretch (UNTESTED HYPOTHESIS)

Date: 17 Dec 2026 (afternoon, America/New_York). Status: DONE. Hypothesis #2 (ancient African DNA clock). Everything here is an untested hypothesis; "ghost" means an unsampled lineage, not a species. Code and raw results: followup/stageZ1/ (lib_Z1.py, pile_Z1.py, fetch_tgeno.py, fetch_ctl2.py, build2.py, final_Z1.py, results/). Plot: [../figures/main/stageZ1_ancient_africa.png](../figures/main/stageZ1_ancient_africa.png).

## Question
Stages T/V/X found a 34-kb chr10 stretch (hg19 chr10:66,424,408-66,458,668; hg38 chr10:64,664,651-64,698,911), called D here, that is nearly identical to the Altai Denisovan, carried by about 13% of African haplotypes and 0 of 2,992 non-African haplotypes in 1000 Genomes, and that looks like clean diploid DNA at 30x (Stage X). Do open ancient African genomes carry D, and how far back?

## Short answer
1. **Yes: one ancient South African genome carries D on both copies.** Ballito Bay A (the "Ballito Bay boy", KwaZulu-Natal, about 1,900 years old, 13x deep at the 83 D sites): 357 of 362 reads at the 30 damage-safe (transversion) D sites show the D letter (98.6%); across all 83 sites 1,023 of 1,084 (94.4%). That is the pattern of a person with D on both chromosomes. The 5 other South African ancient genomes read at the same sites (Ballito Bay B, Eland Cave, Newcastle, Mfongosi, Vaalkrans hair) show no D.
2. **What that means and does not mean.** D was already present in southern Africa at least about 1,900 years ago, long before European colonisation and before most recent migrations, which is consistent with D being an old African variant and rules out a very recent import. It does **not** date D itself: 1,900 years is tiny next to the 600,000-800,000 years of the family-tree split. It also does not separate the ordinary "old shared leftover" explanation from the "ancient mixing" explanation.
3. **Mota and Shum Laka: no D seen, but data are thin.** Mota (Ethiopia, about 4,500 years) and Shum Laka I10871 (Cameroon, about 7,900 years) have diploid shotgun calls at only 2 of the 83 sites, both non-D. That is weak evidence for non-carrier, nothing more.
4. **Rough screen of 351 ancient Africans from the public AADR table** (only 2 usable D sites, patchy capture data): 10 individuals show D at both checked sites (candidates, not confirmed). 4 are southern African foragers (Oakhurst, 2 at Matjes River, Brak River; about 2,300-7,800 years old), 1 is Malawi_LSA I4422 (about 5,150 years), and 5 are East or North African. This is a hint to follow up, not a result.
5. **No ancient West African data exist at read level here.** The only West-Central African ancient genomes available are Shum Laka (Cameroon), and their aligned shotgun BAMs are not indexed on ENA. So Stage Z1 cannot say when the West-Africa-only version appeared.

## Sources (all open)
- 83 D-specific sites: stageX/results/D_specific_sites_hg38.json (from Stage T/X, 1000 Genomes NYGC 30x; Byrska-Bishop et al. 2022 Cell, doi:10.1016/j.cell.2022.08.004). hg19 = hg38 + 1,759,757 across the whole tract; checked against the UCSC hg19ToHg38 chain for all 83 (0 mismatches).
- Read-level shotgun BAMs (hs37d5, indexed, sliced remotely by HTTP range with pysam 0.24.1 / htslib; only chr10 window +-200 bp): ENA PRJEB22660 (Schlebusch et al. 2017, Science 358:652, doi:10.1126/science.aao6266) and ENA PRJEB40005 (Coutinho et al. 2021, Am J Phys Anthropol, doi:10.1002/ajpa.24236). Reads kept: MAPQ >= 20, base quality >= 20.
- Allen Ancient DNA Resource (AADR) v66.p1, Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0 licence (Mallick et al.; Lipson et al. 2020 Nature doi:10.1038/s41586-020-1929-1; Lipson et al. 2022 Nature doi:10.1038/s41586-022-04430-9; Llorente et al. 2015 Science doi:10.1126/science.aad2879 for Mota, SRA PRJNA295861). Used: 1240K and 2M SNP lists, annotation table, and single-SNP genotypes pulled by HTTP range from the packed TGENO files (about 600 people: 351 ancient African plus modern controls).
- Not usable: Mota raw reads (SRA PRJNA295861 is unaligned FASTQ, 130 GB+, no slicing); Shum Laka WGS BAMs (ENA PRJEB32086, 240 GB, no index file); Lipson 2022 capture BAMs (PRJEB49291, only reads near 1240k targets; would add little over AADR and cost about 100 MB of indexes); Taforalt/Takarkori capture and FASTQ data (PRJNA422662, PRJEB84057).

## Table 1. Read-level results at the 83 D sites (shotgun genomes)
D fraction = reads with the D letter / reads at the 83 sites (all 83: includes C/T and G/A sites that old-DNA damage can distort). "Safe sites" = the 30 transversion sites (damage cannot fake or hide D). Carrier call: 3-way likelihood on safe-site reads, 2% error, priors 1.7% / 22.6% / 75.7% for D on both / one / no copy (from the 13% African frequency).

| Sample | Location | Age (years) | Sites covered of 83 | Reads at 83 sites (mean depth) | D reads / reads, all 83 | D reads / reads, 30 safe sites | Carrier call (posterior) | Accession and citation |
|---|---|---|---|---|---|---|---|---|
| Ballito Bay A ("Ballito Bay boy") | KwaZulu-Natal, South Africa | ~1,900 (1,888 BP) | 83 | 1084 (13.1x) | 1023 / 1084 (94.4%) | 357 / 362 (98.6%) | carries D on both copies (1.000) | ENA PRJEB22660 / ERR2126376; Schlebusch et al. 2017 Science, doi:10.1126/science.aao6266 |
| Ballito Bay B | KwaZulu-Natal, South Africa | ~2,000 (2,037 BP) | 46 | 81 (1.0x) | 2 / 81 (2.5%) | 1 / 29 (3.4%) | no D (non-carrier) (1.000) | ENA PRJEB22660 / ERR2126377; Schlebusch et al. 2017, doi:10.1126/science.aao6266 |
| Eland Cave | Drakensberg, South Africa | ~500 (491 BP) | 83 | 886 (10.7x) | 2 / 886 (0.2%) | 0 / 287 (0.0%) | no D (non-carrier) (1.000) | ENA PRJEB22660 / ERR2126381; Schlebusch et al. 2017, doi:10.1126/science.aao6266 |
| Newcastle | KwaZulu-Natal, South Africa | ~450 (435 BP) | 83 | 974 (11.7x) | 4 / 974 (0.4%) | 2 / 353 (0.6%) | no D (non-carrier) (1.000) | ENA PRJEB22660 / ERR2126383; Schlebusch et al. 2017, doi:10.1126/science.aao6266 |
| Mfongosi | KwaZulu-Natal, South Africa | ~400 (390 BP) | 83 | 603 (7.3x) | 0 / 603 (0.0%) | 0 / 219 (0.0%) | no D (non-carrier) (1.000) | ENA PRJEB22660 / ERR2126382; Schlebusch et al. 2017, doi:10.1126/science.aao6266 |
| Vaalkrans Shelter (hair) | Western Cape, South Africa | ~200 (indirect date) | 33 | 81 (1.0x) | 0 / 81 (0.0%) | 0 / 19 (0.0%) | no D (non-carrier) (1.000) | ENA PRJEB40005 / ERR4507348; Coutinho et al. 2021 Am J Phys Anthropol, doi:10.1002/ajpa.24236 |

Ballito Bay A: 6 of the 83 sites show more than 20% non-D reads (hg19 66,428,410; 66,428,464 with 2 D / 25 other; 66,429,844; 66,437,550; 66,441,379; 66,445,207), so its D copy differs from the 1000 Genomes D consensus at a few places (private changes or recombination). Reads in the window are mostly D-like, so the call stands. 1000 Genomes NYGC 30x depth/mapping checks (Stage X) argued against a copy-number or mapping artifact.

## Table 2. AADR genotype look at 2 usable D sites (named individuals)
Only 2 of the 83 D sites (hg19 66,448,912 and 66,449,229) are both on the AADR 2M panel and behave like D markers in modern controls (modern African 2M frequency of D letter 13-18%; modern non-African 2-5%). Two more panel sites (66,427,369, 66,426,823) were dropped because modern non-Africans or Africans show the wrong frequency there (66,427,369: 50% in Africans but 8.5% non-Africans; 66,426,823: about 100% everywhere), so they are not diagnostic. Calls prefer diploid shotgun (.DG), then shotgun (.SG), then capture (.AG). Most ancient data are one random read per site, so "D seen" is one read.

| Individual | Group | Location | Age (BP) | Sites with data (of 83) | 66,448,912 | 66,449,229 | Call | Source |
|---|---|---|---|---|---|---|---|---|
| mota | Ethiopia_MotaCave_4500BP | Mota Cave (Gamo Highlands) | 4470 | 2 | non-D | non-D | no D seen | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I10871 | Cameroon_ShumLaka_SMA | Shum Laka (Northwest, Mezam, Santa) | 7913 | 2 | non-D | non-D | no D seen | LipsonReichNature2020 https://doi.org/10.1038/s41586-020-1929-1 (ENA:PRJEB32086) |
| I10872 | Cameroon_ShumLaka_SMA | Shum Laka (Northwest, Mezam, Santa) | 7771 | 2 | D | non-D | D at one site only, other site non-D (conflicting) | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I10873 | Cameroon_ShumLaka_SMA | Shum Laka (Northwest, Mezam, Santa) | 3097 | 2 | non-D | non-D | no D seen | LipsonReichNature2020 https://doi.org/10.1038/s41586-020-1929-1 (ENA:PRJEB32086) |
| I10874 | Cameroon_ShumLaka_SMA | Shum Laka (Northwest, Mezam, Santa) | 3135 | 1 | no data | non-D | no D seen | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| doo001 | SouthAfrica_2000BP | Doonside (KwaZulu-Natal coast, eThekwini Muni | 2039 | 2 | non-D | non-D | no D seen | SchlebuschJakobssonScience2017 https://doi.org/10.1126/science.aao6266 (ENA:PRJEB22660) |
| UCT386 | SouthAfrica_1900BP | Faraoskop Rock Shelter (Western Cape, West Co | 1910 | 2 | D | non-D | D at one site only, other site non-D (conflicting) | SkoglundReichCell2017 https://doi.org/10.1016/j.cell.2017.08.049 (ENA:PRJEB21878) |
| I4422 | Malawi_LSA_5200BP | Chencherere (Dedza District, Chongoni Forest  | 5156 | 2 | D | D | D at both sites (candidate carrier) | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I4468 | Malawi_LSA_6000BP | Fingira Rockshelter (Rumphi District, Nyika N | 6039 | 2 | non-D | non-D | no D seen | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I2967 | Malawi_LSA_8500BP | Hora (Mzimba District) | 8018 | 2 | non-D | non-D | no D seen | SkoglundReichCell2017 https://doi.org/10.1016/j.cell.2017.08.049 (ENA:PRJEB21878) |
| I11019 | Malawi_LSA_6000BP | Fingira Rockshelter (Rumphi District, Nyika N | 4300 | 1 | no data | non-D | no D seen | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I4427 | Malawi_LSA_6000BP | Fingira Rockshelter (Rumphi District, Nyika N | 6009 | 1 | no data | non-D | no D seen | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I19529 | Malawi_LSA_15500BP | Hora (Mzimba District) | 15500 | 1 | no data | D | D at the only covered site (weak) | LipsonPrendergastNature2022 https://doi.org/10.1038/s41586-022-04430-9 (ENA:PRJEB49291) |
| I12391 | Kenya_IA_Pastoral | Kasiole 2 (Narok County) | 960 | 2 | D | D | D at both sites (candidate carrier) | PrendergastReichScience2019 https://doi.org/10.1126/science.aaw6275 (ENA:PRJEB31373) |
| I8802 | Kenya_IA_Pastoral-o | Deloraine Farm (Nakuru County) | 1011 | 2 | D | D | D at both sites (candidate carrier) | PrendergastReichScience2019 https://doi.org/10.1126/science.aaw6275 (ENA:PRJEB31373) |
| OAK012 | SouthAfrica_LateHolocene | Oakhurst Rockshelter (Western Cape, Garden Ro | 5681 | 2 | D | D | D at both sites (candidate carrier) | GretzingerSchiffelsNatEcolEvol2024 https://doi.org/10.1038/s41559-024-02532-3 (ENA:PRJEB77188) |
| flo001 | SouthAfrica_MatjesRiver_LSA_Wilton | Matjes River (Western Cape Province, Garden R | 7768 | 2 | D | D | D at both sites (candidate carrier) | JakobssonSchlebuschNature2025 https://doi.org/10.1038/s41586-025-09811-4 (..) |
| flo003 | SouthAfrica_MatjesRiver_LSA | Matjes River (Western Cape Province, Garden R | 3812 | 2 | D | D | D at both sites (candidate carrier) | JakobssonSchlebuschNature2025 https://doi.org/10.1038/s41586-025-09811-4 (..) |
| flo014 | SouthAfrica_GrBrakRivCave_LSA | Gr. Brak Riv. Cave (Western Cape, Garden Rout | 2333 | 2 | D | D | D at both sites (candidate carrier) | JakobssonSchlebuschNature2025 https://doi.org/10.1038/s41586-025-09811-4 (..) |

All 351 individuals are in results/aadr_individuals_v2.json. Summary by region (individuals / with usable data / D at both sites / D at one site only incl. conflicting):

| Region | Individuals | With data | D at both sites | D at one site only | No D seen |
|---|---|---|---|---|---|
| Central Africa (Cameroon, Congo) | 9 | 7 | 0 | 2 | 5 |
| East Africa | 205 | 110 | 3 | 33 | 74 |
| Southern Africa | 43 | 25 | 5 | 5 | 15 |
| North Africa | 94 | 54 | 2 | 17 | 35 |

Why the one-site-only group is unreliable: in ancient capture data the 66,449,229 D letter shows up in about a fifth of people while 66,448,912 (300 bp away, same D haplotype) says non-D, which a real D carrier would not do. Probably reference bias or errors at that site. Treat only "D at both sites" as candidates, and even those are single reads. The modern non-African false-positive rate at each site is 2-5%.

## What this does for hypothesis #2 (ancient African DNA clock)
- Supported (weakly, as an untested hypothesis): D is at least about 1,900 years old in Africa and sits in a southern African forager-related lineage; candidate carriers among older southern African foragers (up to about 7,800 years) point the same way. Modern San carry D at 3/12 haplotypes (Stage T), which fits.
- Not answered: how old D is in West Africa, or whether the West-Africa-only version appeared before or after the shared one. No indexed ancient West African shotgun data are open yet.
- Next free steps if the project lead wants them: (a) pull read-level data for the 10 candidate individuals only if open aligned BAMs exist (Lipson 2022 PRJEB49291 1240k BAMs, about 4 MB index each); (b) test Ballito Bay A's D copy against the 1000 Genomes D haplotypes (shared vs private changes) to see which modern group it is closest to; (c) wait for an ancient West African genome with an indexed BAM.

## Limits
One deep ancient carrier is an anecdote, not a frequency. Ancient DNA damage was handled by using the transversion-only sites for calls. Ages are radiocarbon or contextual dates from the cited papers (AADR column 10 / paper), not re-derived. Two ancient South African genomes (Ballito Bay B, Vaalkrans) are only about 1x deep, so their no-D calls rest on 29 and 19 reads at safe sites.

## Data used and cleanup
- Downloaded by HTTP range (logged in bytes_Z1.log): about 68.8 MB, of which about 15.5 MB is the AADR annotation + two .ind files, about 51 MB is the six BAM indexes, about 1.9 MB BAM slices (estimated from BGZF offsets), and about 0.4 MB SNP-list and genotype ranges. Plus about 10 MB for the pysam wheel (pip install in a scratch venv, since deleted). Well under the 300 MB limit; cumulative project total after Stage Z1 is about 45.33 GB + 0.07 GB.
- Scratch deleted: venv, AADR annotation and .ind files, genotype pickles. Kept: results/*.json, the code, bytes_Z1.log.

