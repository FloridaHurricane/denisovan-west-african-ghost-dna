# Stage G: is the shared-tract depletion YRI-specific? YRI vs Yoruba, Mandenka, Biaka, Mbuti, San (UNTESTED HYPOTHESIS)

Date: 16 Dec 2026 (ET). Real public data; all interpretation is an untested hypothesis.

## Data (open)
- gnomAD HGDP+1KG phased haplotypes v2 (Koenig et al. 2024, Genome Research; Bergström et al. 2020, Science 367:eaay5012 for HGDP; 1000 Genomes Project 2015). Public bucket: https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr{N}.filtered.SNV_INDEL.phased.shapeit5.bcf (+ .csi), GRCh38, 4,091 samples. Streamed by region with pysam/htslib over HTTPS (bcftools is not installed on the box; pysam does the same indexed range reads). Only BGZF blocks overlapping our sites were read.
- Population labels: HGDP metadata https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/metadata/hgdp_wgs.20190516.metadata.txt (HGDP samples appear in v2 under either the HGDP ID or their SGDP library ID; both were matched). YRI from the 1000G panel integrated_call_samples_v3.20130502.ALL.panel.
- Liftover: UCSC hg19ToHg38.over.chain.gz (same-strand blocks only).

## Sample counts (verified in the v2 file header)
| population | individuals | haplotypes | not in v2 |
|---|---|---|---|
| YRI (1KG) | 106 | 212 | 2 of 108 |
| Yoruba (HGDP) | 21 | 42 | HGDP00927 |
| Mandenka | 21 | 42 | HGDP01284 |
| Biaka | 19 | 38 | 3 |
| Mbuti | 12 | 24 | HGDP00456 |
| **San** | **6** | **12** | none (HGDP has 6 San here, not 2) |

## Method
Same 514 TRACE shared_all6 units (stage E, hg19), same 79,981 Vindija-derived sites (stage E; 71,620 found as biallelic SNPs in v2, 70,327 used after orienting the derived allele against stage E's 1KG YRI derived counts, |difference| <= 6 of 216). Statistic as stage B/E: CSFS weighted 1 hom / 0.5 het, excess = mean(>80%, <100%) / mean(20–80%), gap = shared minus K=10 matched controls. Every population is projected (hypergeometric) to the same 12 haplotypes (San maximum) and, without San, to 24. Controls are matched once (on YRI-based covariates: Vindija-called density, SNP density, YRI-polymorphic and Vindija-derived per called site; no recombination map because stage E's maps were deleted) and reused for every population, so the comparison is paired. 2,000 bootstrap draws over units.

Sanity: stage E's own 1KG YRI spectra through this matching give **-0.23 (-0.39, -0.05)** (stage E: -0.24); gnomAD v2 YRI at 100 haplotypes gives **-0.28 (-0.44, -0.09)**.

## Results (gap, 95% CI)
| population | 12 haplotypes | 24 haplotypes | YRI minus pop (12 hap) | YRI minus pop (24 hap) |
|---|---|---|---|---|
| YRI | -0.06 (-0.14, +0.04) | -0.13 (-0.25, -0.01) | | |
| Yoruba | -0.09 (-0.18, 0.00) | -0.16 (-0.28, -0.05) | +0.04 (-0.01, +0.08) | +0.03 (-0.03, +0.10) |
| Mandenka | +0.01 (-0.09, +0.13) | +0.02 (-0.13, +0.18) | -0.07 (-0.12, -0.01) | -0.15 (-0.22, -0.08) |
| Biaka | -0.10 (-0.21, +0.02) | -0.17 (-0.30, -0.03) | +0.05 (-0.06, +0.16) | +0.04 (-0.11, +0.19) |
| **Mbuti** | **-0.19 (-0.29, -0.08)** | **-0.33 (-0.50, -0.14)** | +0.14 (+0.05, +0.22) | +0.20 (+0.06, +0.32) |
| **San** | **-0.29 (-0.45, -0.12)** | n/a (12 hap) | +0.24 (+0.05, +0.40) | |

Gap size shrinks with fewer haplotypes (coarser bins), so compare populations only at the same projection. Full numbers: results/stageG_san_mbuti.json. Plot: [../figures/supporting/stageG_san_mbuti.png](../figures/supporting/stageG_san_mbuti.png).

## Verdict (untested hypothesis, plain language)
**The depletion is not YRI-specific. It is stronger in Mbuti and strongest in San**, the populations thought to carry the most deeply divergent African ancestry. Yoruba (HGDP) and Biaka match YRI. Mandenka shows no depletion, which I can't explain yet (could be sample or West-African substructure; untested). A West-Africa-only ghost source would predict the opposite ranking (YRI ≥ San/Mbuti). The pattern fits better with something built into the TRACE shared tracts themselves (deep structure, ILS, or ascertainment/covariate effects, see stage H) than with a West-African-specific ghost.

## Caveats
- San n = 6 (12 haplotypes): wide CIs. Mbuti n = 12.
- Controls matched on YRI covariates and without recombination rate; stage H will rematch on recombination, B-statistic, accessibility and GC.
- Site set is stage E's Vindija-derived sites ascertained with 1KG data and hg19 coordinates; liftover drops about 10% of sites (non-biallelic or not present in v2).
- gnomAD v2 genotypes are re-called and phased (shapeit5); a few sites may differ from 1KG phase 3.

## Bytes
- Byte counting: the box-wide /proc/net/dev counter included other traffic (it jumped 3.2 GB in 15 s, impossible for this job, and the first run hard-stopped on it); per-socket counting missed htslib's short connections. I therefore estimate from the CSI index: union of compressed chunks read = 0.793 GB over 620 regions; upper bound with a 1 MB read-ahead allowance per region = 1.42 GB. The aborted first run (chr1 finished, others cut off) and a chr22 test add at most about 0.5 GB. **Stage G: about 0.8 GB, upper bound about 1.9 GB.** Project total about 27.9 GB (upper bound about 29.0 GB) of 30 GB.
- Paid calls: 0.

## Files
fetch_G.py, bytes_estimate.py, stageG_analyze.py, plot_G.py; results/stageG_sites.npz (genotype counts at 71,620 sites per population), results/stageG_san_mbuti.json, results/stageG_bytes_estimate.json; [../figures/supporting/stageG_san_mbuti.png](../figures/supporting/stageG_san_mbuti.png).
