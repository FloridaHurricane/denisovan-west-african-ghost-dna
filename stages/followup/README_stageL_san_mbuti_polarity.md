# Stage L: San/Mbuti and the stage I branch-direction test (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 03:00–03:35 ET, on the shared box. Everything here is exploratory work on an **untested hypothesis**. A "ghost group" means an unsampled lineage, not a named species. Free tools only. Paid or AI Studio calls: 0.

**Question.** Do the very old African haplotype pieces (the deep 2-clade windows from stage I) centre on San and Mbuti? And does the outgroup-direction signal show up when San and Mbuti, not Yoruba, are the target?

## Data and licences
- **gnomAD HGDP+1KG phased v2 BCFs** (GRCh38, 4,091 samples): https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/hgdp1kgp_chr{N}.filtered.SNV_INDEL.phased.shapeit5.bcf
  - Koenig Z et al. 2024 (Genome Res). gnomAD resources are a public open-data bucket.
  - HGDP terms, from the Sanger README (README.data-access.hgdp_wgs.20190516.txt): "This data is freely available with no restrictions on the types of analyses that can be carried out", citing Bergström et al. 2020, Science 367:eaay5012.
  - Local .csi copies from stage H were used, so htslib cached no index files in the working directory.
- **Population labels** come from the HGDP metadata (hgdp_wgs.20190516.metadata.txt). Both HGDP IDs and SGDP library IDs were matched.
  - In v2: San 6, Mbuti 12, Biaka 19, Mandenka 21, Yoruba (HGDP) 21.
  - From 1KG: YRI 106 and EUR+EAS 994 (1000 Genomes panel).
  - The AI-suggested source list proposed "Mbuti 13". The v2 file actually has 12 Mbuti; HGDP00456 is missing, as in stage G.
- **Other inputs:**
  - Liftover: UCSC hg19ToHg38 chain.
  - Ancestral allele: chimpanzee panTro4 base, from the UCSC hg19ToPanTro4 chain plus the UCSC REST sequence API.
  - Vindija33.19 genotypes (Prüfer 2017).
  - hg19 sequence for CpG.
- **Bytes this stage: 2.269 GB** (bytes_L.log). That is **0.27 GB over the ~2 GB guidance**, and the overrun is my mistake:

| Part | GB |
|---|---|
| gnomAD | 1.896 |
| Vindija | 0.324 |
| UCSC | 0.033 |
| Chains and indexes | 0.015 |

- **Why it went over:**
  - The first fetch read the BCF through htslib's remote reader.
  - It did not clip lifted-over chain blocks to the region. Combined with wide index chunks, it read about 10 times more than needed: roughly 0.8 GB wasted on the first 13 scan blocks and 20 windows.
  - I fixed it with an exact-byte reader (stageL/bcfrange.py: finest-level CSI bins, clipped spans). The rest cost about 0.16 GB for 760 windows.
  - I then stopped the scan part to stay close to the cap. **The TRACE-unit part of L2 was not run, and L2 covers only 14 of the 60 stage I scan blocks.**

## What was run
**L1: Yoruba-defined deep windows.**
- These are stage I's 780 q50 sub-windows, with the YRI clade split recomputed from the stage K files.
- At each window's clade-diagnostic sites (alleles matched through YRI frequency), I measured how common the minor (deep) clade is in each population. 735 of 780 windows mapped.
- Calibration: the same measurement in msprime (sim_L.py, 40 × 5 Mb per model, seeds = md5("L"+model)).
  - The target is an 18-diploid San/Mbuti-like sample.
  - In the Ragsdale model the target is the Nama (Khoe-San) deme.
  - In the Gravel-based models it is a SAN branch that splits from the African lineage at 260 ka, with migration with YRI of 1e-5 per generation.

**L2: the same branch test with San+Mbuti as the target.**
- 36 haplotypes, pol_I.py clade split, chimp-polarised, CpG dropped, missing Vindija genotypes excluded.
- 50-kb scan windows over 14 Mb (14 of the stage I scan blocks), q50 depth on the target's own diversity, 1-Mb block jackknife.
- Same msprime models, using the target sample.

## Results
**L1: how often the Yoruba deep clade appears in San+Mbuti, relative to YRI (95% bootstrap CI):**

| Window set | n | San+Mbuti ÷ YRI | San | Mbuti | Biaka | Mandenka | YRI | Non-African |
|---|---|---|---|---|---|---|---|---|
| TRACE shared_all6 | 273 | **1.16 [1.08, 1.24]** | 0.250 | 0.239 | 0.230 | 0.212 | 0.210 | 0.238 |
| Scan shared | 300 | 1.08 [1.01, 1.15] | 0.286 | 0.275 | 0.271 | 0.261 | 0.259 | 0.278 |
| Scan Africa-private | 145 | **1.23 [1.02, 1.44]** | 0.133 | 0.102 | 0.108 | 0.080 | 0.092 | 0.001 |
| Deepest third of windows | 245 | 1.16 [1.09, 1.24] | | | | | | |
| Shallowest third | 245 | 1.09 [0.99, 1.19] | | | | | | |
| West-Africa-only (I2) | 5 | ~0 | 0.000 | 0.001 | 0.027 | 0.013 | 0.021 | 0.001 |

Same measure in the simulations, for Africa-private windows (shared windows in brackets):

| Model | Ratio |
|---|---|
| No ghost group | 2.6 (1.45) |
| Cousins-like | 2.4 (1.38) |
| G450 | 1.7 (1.42) |
| Ragsdale merger | **1.05** (1.22) |

These ratios mostly reflect regression to the mean, because windows were picked where the clade is rare in Yoruba. They are not a ghost signal by themselves.

**L2: San+Mbuti as the target (Vindija reference, q50):**

| Set | Windows (blocks) | A [95% CI] | N_out/N_H [95% CI] |
|---|---|---|---|
| Scan shared | 83 (12) | +0.21 [−0.13, +0.56] | 1.54 [0.48, 2.59] |
| Scan Africa-private | 16 (7) | **+0.67 [+0.48, +0.86]** | **4.64 [1.77, 7.51]** |
| Private, minor clade also in YRI (≥2%) | 11 | +0.58 [+0.19, +0.96] | 3.15 |
| Private, minor clade absent from YRI | 2 | +0.60 | too few windows |

Same test in the simulations:

| Model | Shared A / N_out/N_H | Private A / N_out/N_H |
|---|---|---|
| No ghost group | +0.02 / 0.72 | +0.13 / 0.99 |
| Ragsdale merger | +0.06 / 0.70 | +0.31 / 1.32 |
| Cousins-like | +0.25 / 1.02 | **+0.65 / 3.08** |
| G450 | +0.01 / 0.71 | +0.10 / 0.87 |

The real private minor clades are shared between San and Mbuti: the median San share of the minor clade is 0.26, against 0.33 expected from sample sizes.

## What it means (plain verdict)
- **The deep pieces lean only a little toward San/Mbuti.**
  - Yoruba's deep minor clades are about 1.1–1.2 times as common in San and Mbuti as in Yoruba, slightly more in San.
  - The deepest windows lean a little more than the shallowest (1.16 vs 1.09).
  - That is far less than models where San and Mbuti sit on a long-isolated branch (1.7–2.6). It matches the Ragsdale model of well-connected African stem groups (about 1.05–1.2).
  - Biaka, Mandenka and Yoruba all carry these clades at similar levels.
  - So the old pieces are **spread across Africa** rather than concentrated in San/Mbuti or in West Africa.
  - The only exceptions are the 5 West-Africa-only windows, which are, by definition, absent from San/Mbuti.
- **The outgroup-direction signal is not West-African-specific.**
  - With San+Mbuti as the target, their own Africa-private deep windows show the same strong outgroup pattern (A +0.67, N_out/N_H 4.6) as Yoruba windows did with Vindija (+0.60, 3.49).
  - Most of those clades are also present in Yoruba.
  - Caveat: stage K showed that the strong private-window value is inflated by a Vindija-specific component, and L2 used Vindija only. The Denisovan check was not repeated here.
- **On "the 2020 and 2026 signals are the same line vs separate lines": a single line became MORE likely,** and a separate West-African line less likely.
  - The deep component that shows up in West Africans shows up in San and Mbuti too, at similar or slightly higher frequency.
  - That fits one old, Africa-wide source or structure behind both the D&S 2020 West African signal and the TRACE 2026 all-human tracts. It does not fit a second, West-Africa-only source.
  - This is still an untested hypothesis.

## Caveats
- L2 is small: 14 Mb, 16 private windows in 7 blocks, so the CIs are wide.
- TRACE units were not run for L2 (byte cap after my bug).
- Pooling San and Mbuti mixes two populations. The clade split could pick up population structure, so in sims each is modelled as one target population.
- Polarisation uses chimpanzee only, so a small error (about 1–2%) goes into the real data but not the simulations.
- The SAN branch in the Gravel-based simulations (260 ka split, 1e-5 migration) is a rough sketch.
- L1 frequencies come from diagnostic sites (at least 3 per window).

## Files
- **Code:** stageL/{fetch_L,bcfrange,sim_L,analyze_L,plot_L}.py
- **Results:** stageL/results/stageL_san_mbuti.json, stageL_windows.json; byte log stageL/bytes_L.log
- **Plot:** stageL_polarity.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*

## Sources
- Bergström A et al. 2020. Science 367:eaay5012 (HGDP).
- Koenig Z et al. 2024. Genome Res (gnomAD HGDP+1KG).
- The 1000 Genomes Project Consortium 2015. Nature 526:68.
- Prüfer K et al. 2017. Science 358:655.
- UCSC Genome Browser chains and API (Kent WJ et al. 2002; panTro4: Chimpanzee Sequencing and Analysis Consortium 2005).
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025.
- Schlebusch CM et al. 2017. Science 358:652.
- Durvasula & Sankararaman 2020. Sci Adv 6:eaax5097.
- Zhang et al. 2026. Science 393 (TRACE; still being checked).
- msprime (Kelleher 2016; Baumdicker 2022).
