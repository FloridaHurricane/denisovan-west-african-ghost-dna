# Checkpoint 2: reproducing the main observed statistic of Durvasula & Sankararaman 2020 (16 Dec 2026, ET)
**UNTESTED HYPOTHESIS. This reproduces a published observation. It does not test whether a ghost population exists. No model fitting or simulation was done (that is checkpoint 3).**

## 1. What the statistic is (from the paper and supplement)
Sources: the PMC7015685 full text (Materials and Methods) and the supplement aax5097_SM.pdf (obtained through Europe PMC's supplementaryFiles service).
- **CSFS (conditional site frequency spectrum).** Take autosomal SNPs where *a randomly sampled allele* from an archaic genome is **derived**. Count how many of the n chromosomes in a modern population carry the derived allele (k = 1…n−1).
- **Theory** (Chen et al. 2007): if the ancestor was at equilibrium and there was no gene flow after the split, the CSFS is **flat (uniform)**. D&S instead see a **U shape**: an excess of low- and high-frequency derived alleles and a dip in the middle. The *high-frequency excess* is the part a no-introgression model can't fit.
- **Data D&S used.** 1000 Genomes phase 3 (release 20130502), with ancestral alleles from the 1000G INFO/AA annotation. The **high-coverage Vindija** Neanderthal is the main conditioning genome, with the high-coverage Denisovan alongside. Archaic genotypes are snpAD calls from Prüfer 2017, at MQ ≥ 25 and mapability 100, with **no extra GQ filter** (fig. S4; GQ ≥ 30 or 50 changed little, fig. S8). Autosomal SNPs only.
- **Sample sizes and projection.** fig. S4 uses all individuals: YRI 108 (216 chromosomes), MSL 85, ESN 99, GWD 113. For ABC fitting and some statistics, they **projected down to 50 individuals** (100 chromosomes) with the hypergeometric distribution (S5.2). fig. S6 shows CEU and CHB at n=100.
- **Published numbers to compare against:**
  - **(a) S4.2:** "We take the CSFS computed on 108 YRI individuals… and project it down to 50 individuals to obtain a **mean count of 8,800**" across the 20–80% frequency bins. This is the one exact genome-wide number in the text.
  - **(b) fig. S4a (YRI, Vindija), read by eye from the figure. These are approximate:** bin 1 ≈ 25,000; bin 215 ≈ 23,000 (Vindija) and ≈ 30,000 (Denisovan); a mean line ≈ 5,500; a trough ≈ 4,000 near bins 80–100.
  - **(c) Qualitative claims:** a U shape in all four West African populations and in CEU and CHB. Vindija and Denisovan give nearly identical spectra in Africans except in the lowest bins.

## 2. Data route and download size
- **1000G phase 3 v5b genotypes (hg19)**, streamed by region using the .tbi index and HTTP byte ranges from ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/. This is about **6.5 MB of compressed data per 250 kb** (about 26 MB/Mb), because each row carries all 2,504 samples. No public per-population allele-count file covers YRI/MSL/ESN/GWD; the phase 3 INFO only gives continental frequencies.
- **Vindija33.19 snpAD calls (the exact files D&S used)** came from cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chr*_mq25_mapab100.vcf.gz (tabix). These are all-sites files at about 19 MB/Mb.
- **Cheaper route tried and blocked:** a 4-archaic variable-sites BCF on Zenodo (record 7246376, CC-BY-4.0, about 1.44 GB for all autosomes). The probe worked once, then Zenodo returned **403 "unusual traffic from your network"** twice, so I stopped that route.
- **Not used:** the Denisovan, to save bandwidth. The paper reports it gives a nearly identical CSFS.
- **Random subset.** 600 random 250 kb hg19 windows were drawn uniformly over the autosomes (seed 20261216; regions.json). 319 were completed: 303 had data and 16 fell in gaps. That is **79.75 Mb, about 2.8% of the autosomes**. EBI throughput dropped to about 60 KB/s mid-run, so I stopped there.
  - Chromosomes 1–8 are over-represented, because the first pass ran in chromosome order before I shuffled.
  - A per-chromosome-weighted version is in the *_weighted files, and the results are the same within error.
- **Downloaded:** 2,038 MB logged, plus about 4 MB of small files (headers, panel, supplement), plus up to about 0.1 GB untracked from transfers cut off when I stopped the download jobs. **Total ≈ 2.05–2.15 GB**, inside the project lead's raised 15 GB plan ceiling.
- **Full-genome sizes (HTTP HEAD, exact):**
  - 1000G v5b autosomes 14,834.5 MB
  - Vindija all-sites 50,504.2 MB
  - Denisovan all-sites 48,493.5 MB
  - Vindija-only full = **65.3 GB**; both archaics = **113.8 GB**. Both exceed the 15 GB plan.
  - A faithful full version only fits if the Zenodo variable-sites BCF (≈1.44 GB) becomes reachable again: about **16.3 GB** (14.8 + 1.4), which needs the project lead's OK. Otherwise a larger random subset at about 26 MB/Mb is the option.

## 3. Our CSFS (Vindija; weight = probability a random Vindija allele is derived: 1 hom-derived, 0.5 het)
Filters: biallelic SNPs (VT=SNP), AA equal to REF or ALT (both upper- and lower-case), Vindija genotype present in the mq25/mapab100 file, and k = 1…n−1. Error bars are a delete-one-region block jackknife (303 blocks). Counts are scaled to the genome by 2,881 Mb / 79.75 Mb.
| | ours | D&S published |
|---|---|---|
| **YRI projected to 50 inds, mean count in 20–80% bins (genome-scaled)** | **8,666 ± 307** (weighted: 8,640 ± 380) | **8,800** (S4.2) |
| YRI full n=216: mean over all bins | 5,467 | ≈5,500 (fig. S4a mean line) |
| YRI full: bin 215 (all but one chromosome derived) | 26,065 ± 3,286 | ≈23,000 (fig. S4a) |
| YRI full: trough (9-bin smoothed minimum, bin ≈87) | 3,352 | ≈4,000 (fig. S4a) |
| YRI full: bin 1 | 41,707 ± 2,622 (bin 2 ≈ 22,000) | ≈25,000 (fig. S4a) |
| YRI proj. 50: high-frequency excess (mean >80% bins ÷ mean 20–80%) | **1.48 ± 0.06** (flat = 1.0) | U-shape; no number given |
| YRI proj. 50: low-frequency excess (<20% ÷ 20–80%) | 2.10 ± 0.08 | U-shape |

Other populations, projected to 50 individuals (high-frequency excess / low-frequency excess / genome-scaled 20–80% mean):
- MSL 1.57 / 2.18 / 8,655
- ESN 1.48 / 2.11 / 8,630
- GWD 1.58 / 2.10 / 8,624
- **CEU 2.62 / 1.52 / 6,809**
- CHB 2.45 / 1.41 / 6,707

All four West African groups are U-shaped and nearly identical, as D&S state. CEU and CHB are U-shaped too, as D&S state (fig. S6). They have a smaller middle and larger extreme bins, which fits their bottleneck history; D&S discuss this in section S8.

Robustness: using only high-confidence (upper-case) AA calls gives a YRI high-frequency excess of 1.49. Using one random Vindija allele instead of the 0.5 weight gives 1.48.

## 4. Verdict: **REPRODUCED** (main observed result), with two small differences
- The U-shaped CSFS with a clear high-frequency excess is there in YRI (1.48 ± 0.06 vs a flat 1.0, more than 7 SE) and in MSL, ESN and GWD.
- The one exact published number, the 8,800 mean count, is matched within 2% (8,666 ± 307).
- The full-sample mean (≈5,500) and the high end (bin 215) agree within error with what can be read off fig. S4a.
- **Differences:**
  - Our lowest bin (k=1) is about 1.7× the fig. S4a reading, though our bin 2 matches it. The figure may start at a different bin, or singletons may have been handled differently. Either way it doesn't affect the high-frequency excess that drives the ghost inference.
  - Our trough is about 15% deeper than the eyeballed ≈4,000.
- **Limits:**
  - 2.8% random subset (chromosomes 1–8 over-represented, with a weighted check done).
  - Vindija only; Denisovan not rerun.
  - fig. S4 values are read by eye.
  - Reproducing the *observation* says nothing yet about its *cause*. Ghost introgression, deep African population structure (Ragsdale et al. 2023), ancestral misidentification or other model misspecification can all produce U-shaped CSFS. D&S argue against artefacts in section S1. Checkpoint 3 is where models get compared.

## 5. Checkpoint 3 estimate (not started)
- **Box:** 8 CPU cores and 15 GB RAM. msprime is a free pip install.
- **Plan:**
  - Simulate the CSFS (YRI n=100 after projection, one Vindija-like chromosome) under a no-ghost baseline, such as the Prüfer 2017 / Gravel-type models D&S used, and under D&S model C.
  - Fit each to this CSFS with D&S's multinomial composite likelihood and goodness-of-fit test, plus a small ABC grid.
- **Time:** about 5–30 s per 100 Mb replicate for 100 chromosomes plus archaic lineages (to be benchmarked first).
  - A focused comparison (a few hundred replicates per model plus a coarse grid of about 2–5k runs) would take **about 2–15 hours** on 8 cores.
  - A full D&S-scale ABC (75,000 × 100 Mb per model) would take **about 1–3 days**.
- **No large downloads needed.** Simulations use the CSFS in csfs_bins.csv.

## Sources and licences
- Durvasula A, Sankararaman S (2020) Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097 (PMC7015685; CC BY-NC 4.0). Main text, plus the supplement from Europe PMC.
- 1000 Genomes Project Consortium (2015) Nature 526:68. Phase 3 v5b release, IGSR, free to use without restriction (IGSR data reuse policy).
- Prüfer K et al. (2017) Science 358:655 (Vindija33.19 high-coverage genome, snpAD calls, MPI-EVA cdna.eva.mpg.de). A public research release with no formal licence stated; cite the paper.
- Zenodo 7246376 (Skov/Moorjani lab 4-archaic BCF, CC-BY-4.0): access attempted, but blocked (403).
- Chen H, Green RE, Pääbo S, Slatkin M (2007) Genome Res. 17:1505 (CSFS theory, as cited by D&S).
- Context: Ragsdale et al. 2023 (Nature, weakly structured stem) is the main alternative explanation (see ../references.md).

## Files
fetch_regions.py (region streaming with byte accounting); csfs.py (CSFS, projection, jackknife, plot); regions.json; pop_sizes.json; csfs_summary.json and csfs_summary_weighted.json; csfs_bins.csv and csfs_bins_weighted.csv (per-bin counts, SE, genome-scaled counts, proportions; full and projected-to-50); csfs_reproduction.png and csfs_reproduction_weighted.png. Scratch files (per-region arrays, indices, venv, supplement) were deleted.
