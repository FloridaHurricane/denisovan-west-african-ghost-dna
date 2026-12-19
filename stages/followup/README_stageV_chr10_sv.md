# Stage V: structural-variant check of the chr10:66.42-66.46 Mb (hg19) Denisova-like haplotype D

Status: **untested hypothesis work**, run 17 Dec 2026 (ET). Open data only, free local Python, 0 paid AI Studio calls. "Ghost group" / "Denisova-like" describe haplotype similarity, not species.

## Question
Stage T found a pan-African haplotype class D (183 of 5,008 1000 Genomes haplotypes; 13% of African haplotypes, 0 in Europe, East Asia and South Asia) that is nearly identical to the Altai Denisovan over chr10:66,424,408-66,458,668. The tract sits in a structural-variant-rich region, so Stage T could not rule out a copy-number or mapping artifact. Does D tag a known 1000 Genomes structural variant?

## Method (code in stageV/)
- Streamed by tabix range: the 1000 Genomes phase 3 integrated SV genotypes (ALL.wgs.mergedSV.v8.20130502; Sudmant et al. 2015) for chr10:66.35-66.65 Mb, chr10:122.38-122.46 Mb and chr1:153.43-153.51 Mb, and the phase 3 v5b SNP genotypes for chr10:66.39-66.50 Mb and small windows at the other two loci.
- Rebuilt D exactly as Stage T did (1,638 ancestral-allele-polarised SNPs in 66,424,000-66,484,000; average-linkage clusters cut at 40 mismatches; Stage T clusters 1 and 3). Check: 183 D haplotypes, **26 of 26 population counts identical** to Stage T, and the D status of all 6 TRACE DEN-labelled individuals reproduced.
- For each SV: phased haplotype r2 with D, genotype (0/1/2 copies) r2, 2x2 haplotype tables and 3x3 genotype tables in YRI, LWK, all Africans, non-Africans and all samples (stageV/results/stageV_chr10_sv.json); which haplotype clusters carry each SV.

## Results
| SV (1000G phase 3) | hg19 span | carrier haplotypes | carriers on D | hap r2 with D: YRI / LWK / AFR / non-AFR |
|---|---|---|---|---|
| copy-number gain DUP_gs_CNV_10_66401575 | 66,401,575-66,458,411 | **1** (one East Asian sample) | 0 | 0 / 0 / 0 / 0 |
| deletion UW_VH_15607 | 66,428,986-66,430,184 | 6 | 0 | 0.0005 / 0 / 0.0007 / 0 |
| deletion BI_GS_DEL1_B4_P1754_108 | 66,434,892-66,435,484 | 9 | 0 (8 on other African-only clusters) | 0.001 / 0.007 / 0.001 / 0 |
| deletion BI_GS_DEL1_B3_P1754_31 | 66,435,091-66,439,037 | 16 | 0 (15 on other African-only clusters) | 0.004 / 0.008 / 0.002 / 0 |
| deletion DEL_pindel_31216 (88 bp) | 66,441,812-66,441,900 | 40 | 0 | 0.004 / 0.005 / 0.004 / 0 |
| deletion DEL_pindel_31213 (5 bp, common) | 66,420,129-66,420,443 | 1,251 | 0 | 0.029 / **0.108** / 0.042 / 0.001 |
| deletion UW_VH_25366 (common) | 66,398,762-66,400,749 | 1,554 | 46 | 0.0001 / 0.014 / 0.002 / 0.001 |

- The highest r2 anywhere is 0.108 (LWK). It comes from D haplotypes **never** carrying the common 5-bp deletion just before the tract, which is ordinary negative LD for a distinct haplotype, not tagging.
- **No SV tags D.** None of the 71 haplotypes carrying an SV inside the tract is a D haplotype. The copy-number gain that Stage T flagged is a single carrier in one East Asian sample, where D is absent. No inversions are called in the window.
- **Other two Stage T DEN loci.** chr10:122.42 Mb: 3 SVs (a CNV and a DUP from one carrier each, a deletion 122,425,997-122,427,463 in 5 haplotypes); none is carried by the Stage T DEN individuals (NA19238, NA19320). chr1:153.47 Mb: 7 SVs, all with 1-2 carrier haplotypes; none in the DEN individuals (NA18489, NA18504, NA19200).

## Verdict
Within what the 1000 Genomes SV call set can see, **haplotype D is an ordinary non-SV haplotype**: it is not linked to the copy-number gain, the deletions inside the tract, or any other called SV. With Stage T's normal genotype quality, sequencing depth and Hardy-Weinberg proportions, this lowers the chance that D is a copy-number or mapping artifact. It does not settle where D came from (archaic gene flow, an old human lineage kept in Africa, or a shared older source all stay open).

## Limits
- The 1000 Genomes SV calls come from low-coverage sequencing and miss many SVs, especially small ones and those in repeats (59% of this tract is repeat). Unseen or uncalled copy-number variation and paralog mis-mapping are not excluded. Read-depth in high-coverage genomes (e.g., the NYGC 30x set) would be a stronger test.
- The gain call itself is from GenomeSTRiP and may be imprecise; the DGV losses listed in Stage T that are not in the 1000G set were not tested.

## Bytes
Stage V streamed **4.96 MB** (bytes_V.log: 4,961,842 bytes, including indexes, headers and the sample panel). Cumulative about 45.24 GB (upper bound about 47.4 GB) of the 50 GB cap. Scratch deleted.

## Sources
- Sudmant et al. 2015, Nature 526:75-81 (1000 Genomes phase 3 structural variants, ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz, ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/integrated_sv_map/).
- 1000 Genomes Project Consortium 2015, Nature 526:68-74 (phase 3 v5b genotypes and sample panel).
- Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874 (corrected 11 Sep 2026); TRACE tracts, Zenodo doi:10.5281/zenodo.19685110 (used via Stage T labels).
- Pruefer et al. 2017, Science 358:655 (Altai Denisovan / Neanderthal genotypes used in Stage T to define D).
- Stage T: README_stageT_chr10_locus.md.
