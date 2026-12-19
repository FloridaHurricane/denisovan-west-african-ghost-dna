# Stage W: does balancing selection explain the Africa-private driver windows, the chr10 Denisova-like locus or the Stage E depletion? (+ size plan for a 30x read-depth check)

Status: **untested hypothesis work**, 17 Dec 2026 (ET). Open data only, free local Python, 0 paid AI Studio calls, no cloud agents. "Ghost group" means an unsampled ancient human lineage, not a species.

## Data
BetaScan top-1% Beta scores for all 26 1000 Genomes populations (hg19): Siewert & Voight 2017, Mol Biol Evol 34:2996, Zenodo doi:10.5281/zenodo.7842399, file SiewertEA_BetaScores_revised.tar.gz (15,055,861 bytes), licence CC-BY-4.0. About 6,000-7,000 top-scoring SNPs per population, each with the span of its "balanced haplotype". Beta was computed in 1-kb windows (p=20, unfolded) only in regions passing the 1000G strict mask and a RepeatMasker filter. Not used: the BetaScan2 (Siewert & Voight 2020, Genome Biol Evol 12:3873) standardized scores; they are not in this archive. The 1.8 GB genome-wide file was not downloaded.

## Method (code in stageW/)
- A window is a **hit** if it overlaps the merged balanced-haplotype span of a top-1% SNP in the YRI (primary), in any of 5 African populations (YRI, LWK, ESN, MSL, GWD; AFR5), or in 5 European populations (negative reference). A stricter "core SNP inside the window" version gives the same picture (in the JSON).
- Targets: 150 Yoruba and 87 San+Mbuti Africa-private 10-kb windows (hg19, Stage S table), split into the 14 and 10 driver windows of the Vindija-minus-Denisova excess vs the rest; the three DEN driver loci; the 514 TRACE all-six-population shared tracts (24.8 Mb, Stage B list).
- **Matched controls.** For each target, (i) nearby windows 20-500 kb away, and (ii) 120-300 random genome-wide windows of the same size, both drawn only from windows whose strict-mask fraction (D&S 2020 50-kb table) is within +-0.10 of the target's and that do not overlap other targets. p-values: one control per target drawn 10,000-20,000 times (one-sided, enrichment).
- **Caveat on fairness:** no genome-wide diversity covariate was available, and Beta is high where intermediate-frequency variants are plentiful, so any deep window can score. Hence the internal comparisons (driver vs non-driver private; terciles of d_XY) and the nearby control are the fair ones; the genome-wide control is generous to the null for deep windows.

## Results
Baseline: a random callable 10-kb window overlaps a YRI top-1% haplotype 1.6% of the time (AFR5 2.0%, EUR5 3.0%).

| Target | n | YRI-span hits | expected nearby / genome | p (nearby / genome) |
|---|---|---|---|---|
| Yoruba private windows | 150 | 1 | 2.2 / 2.4 | 0.89 / 0.91 (not enriched) |
| ...driver windows | 14 | 1 (chr9:120.65 Mb, TLR4) | 0.23 / 0.22 | 0.21 / 0.20 |
| ...non-driver private | 136 | 0 | 2.0 / 2.1 | 1.0 / 1.0 |
| San+Mbuti private | 87 | 0 | 1.4 / 1.3 | 1.0 / 1.0 |
| ...driver windows | 10 | 0 | 0.17 / 0.11 | 1.0 / 1.0 |
| Yoruba drivers, +-50 kb | 14 | 3 (3 loci: TLR4, BNIP2, FERMT1-region at chr9:120.65, chr15:60.02, chr20:6.36) | 0.87 / 0.90 | 0.054 / 0.057 |
| Yoruba private, +-50 kb | 150 | 11 | 11.5 / 11.9 | 0.61 / 0.65 |
| San+Mbuti private, +-50 kb | 87 | 5 | 7.3 / 6.9 | 0.87 / 0.83 |

- **Deep private windows are not balancing-selection windows.** Yoruba private windows are slightly depleted, not enriched. Hit rate does not rise with d_XY (0/50, 0/50, 1/50 by tercile).
- **Drivers:** one of 14 overlaps a hit (the chr9 window inside the TLR4 balanced haplotype); widened to +-50 kb, 3 of 14 vs 0.9 expected, p about 0.055, not significant after the several comparisons made and only 3 loci. The two chr10 windows at 66.44 and 66.50 Mb have no call. Driver vs non-driver (Fisher) p=0.09; permuting driver labels within d_XY terciles p=0.26.
- **chr10 haplotype-D locus:** zero top-1% calls in any of the 26 populations within +-300 kb. The nearest YRI balanced haplotype is 1.14 Mb away (chr10:67.60 Mb); the nearest in any population, 1.14 Mb (FIN). The typical distance for a random chr10 position is about 0.7 Mb (YRI) / 0.5 Mb (any population), so this locus is ordinary. Nothing about D looks like long-term balancing selection (D is at 13% in Africa, 0 outside; BetaScan would need a persistent intermediate-frequency pattern).
- **Other DEN loci:** chr10:122.42 Mb: nearest YRI haplotype 485 kb, any pop (JPT) 112 kb; chr1:153.47 Mb: nearest 446 kb (YRI; also BEB 443 kb). No hits.
- **TRACE all-human shared tracts (514):** 44 overlap a YRI hit (8.6%), 57 an AFR5 hit (11.1%), 64 an EUR5 hit (12.5%). Versus nearby controls: x1.17 (p=0.15), x1.30 (p=0.019), x1.19 (p=0.066). Versus genome-wide: x2.3-2.4 (p<0.0001). So shared tracts sit in regions with more BetaScan hits than the average genome, only mildly more than their immediate neighbourhood, and the excess is as large for Europeans as for Africans: it is a regional property (deep, variable haplotype structure), not an African- or ghost-specific signal.
- **Stage E depletion gap (shared tracts minus matched controls; baseline -0.237 [-0.40, -0.04]):**
  - excluding YRI-hit units (470 units): **-0.29** [-0.44, -0.11]; excluding AFR5-hit units (457): **-0.32** [-0.48, -0.13].
  - hit units only (44 / 57 units): -0.07 [-0.55, 0.34] / -0.03 [-0.42, 0.32]; hit minus non-hit difference +0.22 [-0.29, +0.66] / +0.29 [-0.15, +0.70], p 0.45 / 0.22.
  - high-confidence stratum (min-pop posterior >=0.95): -0.513 becomes -0.533 (YRI) / -0.543 (AFR5) after exclusion.
  So the depletion gets slightly stronger, not weaker, once balancing-selection windows are removed. The BetaScan-hit units drive none of it.
- **Stage U depth gradient (S tracts, chr18-22):** only 1 of 230 tracts overlaps a hit. R by posterior 1.26 / 1.44 / 1.69 is unchanged (1.25 / 1.44 / 1.69 after exclusion).

## Verdict (untested hypothesis)
Balancing selection (as BetaScan sees it in 1000 Genomes) does **not** explain the driver windows, the chr10 Denisova-like haplotype D, or the Stage E depletion paradox. Africa-private deep windows are not enriched for BetaScan hits; D and the other two DEN loci have no call nearby; removing BetaScan-hit shared tracts leaves the depletion gap and the Stage U confidence gradient intact (the gap grows a little). A weak, non-significant hint remains that a few driver loci (TLR4, BNIP2 and a FERMT1-region locus) sit near balanced haplotypes; that is 3 loci and consistent with chance.

## Limits
- BetaScan top-1% lists only the top scoring SNPs, in strict-mask and non-repeat regions; low power for 14 windows (about 0.2 expected hits). A positive result would have been informative; the null is only moderately informative for a repeat-rich locus like chr10:66.42 Mb, which the filters may exclude (so "no call" there can mean "not testable"). Callability at the exact tract was not checked because the 129 MB strict mask file exceeded the download plan.
- Controls match callability, not diversity; the within-data driver vs non-driver comparison covers that.
- Shared-unit tests treat units as independent; neighbouring units cluster, so p-values are somewhat optimistic.

## Part 2: size plan for a 30x read-depth check at chr10:66.40-66.46 Mb (hg19) = chr10:64,664,651-64,698,911 (hg38). READ-ONLY, nothing downloaded beyond metadata. Needs the project lead's OK.
- **Source:** NYGC 30x GRCh38 CRAMs of the 2,504 phase 3 samples (ENA study ERP114329), CRAM + .crai at https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/<ERR id>/<sample>.final.cram (HTTP range requests work; e.g. NA19144 is 16.67 GB, its .crai 1.39 MB). Sample table: 1000G_2504_high_coverage.sequence.index at the IGSR FTP (coverage about 36x).
- **Samples:** 10 homozygous-D carriers (all that exist in YRI+LWK: 3 YRI, 7 LWK; includes TRACE-DEN individuals NA18504, NA19144, NA19200) + 10 non-carriers (5 YRI, 5 LWK). List: stageW/results/stageW_30x_sample_plan.tsv.
- **Measured on one .crai (NA19144):** 185 kB per slice; the D tract touches 2 slices (0.37 MB); tract +-100 kb touches 8 slices (1.42 MB).
- **Plan A (recommended, 20 samples, tract +-100 kb for flank-normalized depth): about 65 MB** (20 x [1.39 crai + 1.42 slices + about 0.2 header] = 60 MB, plus pysam wheel 4.0 MB and 0.4 MB reference window). The box has no samtools; pysam is needed. Decoding needs the reference: use a local FASTA window from UCSC hg38, padded with N, rather than letting htslib pull all of chr10 from ENA.
- **Plan B (tract +-10 kb only): about 43 MB**, but loses the flank normalization.
- **Plan C (no CRAM, 30x SV genotypes of 3,202 samples from the NYGC phased SNV/indel/SV panel and the Illumina ensemble SV callset): about 1-3.5 MB** (indexes already fetched: 1.57 MB). Gives called CNV/DEL status, not raw depth.
- Test: depth in the tract divided by depth in the +-100 kb flanks, homD vs noD (a copy-number gain would show 1.5 vs 1.0).

## Bytes
Stage W downloaded **19.857 MB** (bytes_W.log): BetaScan archive 15.056, 30x indexes and sample tables 4.8 (sequence index 0.98, one .crai 1.39, SV tbi 1.57, ped 0.10, chain 0.23, PyPI json 0.48, listings and Zenodo record 0.05). Cumulative about 45.26 GB (upper bound about 47.4 GB) of 50. Scratch deleted.

## Sources
- Siewert KM, Voight BF 2017. Mol Biol Evol 34:2996-3005, doi:10.1093/molbev/msx209; data Zenodo doi:10.5281/zenodo.7842399 (CC-BY-4.0). Siewert KM, Voight BF 2020, Genome Biol Evol 12:3873 (BetaScan2; method only).
- 1000 Genomes Project Consortium 2015, Nature 526:68 (phase 3 and strict mask; D&S window table via Durvasula & Sankararaman 2020, Sci Adv 6:eaax5097).
- Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874; Zenodo 10.5281/zenodo.19685110 (CC-BY-4.0) (TRACE tracts via earlier stages).
- Byrska-Bishop et al. 2022, Cell 185:3426 (NYGC 30x 1000 Genomes data and SV/SNV panel); ENA ERP114329.
- UCSC hg19ToHg38 liftOver chain (Kent et al. 2002).
- Stages E, Q2, R, S, T, U, V READMEs.
