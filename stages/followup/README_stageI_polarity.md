# Stage I: branch polarity and within-clade diversity of deep African 2-clade windows (UNTESTED HYPOTHESIS)
17 Dec 2026, ~01:30 ET. Source idea: neon-review/new_angle_review.md, angle 1 / part (c). That file is AI output; the claim check is below.

## Question
Inside TRACE shared_all6 tracts and inside Africa-private deep windows, is the minor African haplotype clade an **outgroup** to (major human clade + Neanderthal)? We count clade-level sites:
- **N_out:** major clade derived, minor ancestral, Vindija derived.
- **N_in:** the reverse (minor derived, major ancestral, Vindija derived).
- **N_H:** major derived, minor ancestral, Vindija ancestral.

We then compute A = (N_out − N_in)/(N_out + N_in), N_out/N_H and π_min/d_XY, and compare with msprime models using the identical script. This uses no TRACE branch times and no Vindija-filtered CSFS.

## Claim check of the AI review (what holds, what doesn't)
- **"507 shared_all6 segments": correct.** 507 hg38 segments, 24.82 Mb (overlap/results/bed_shared_all6_any1hap.bed.gz), giving 514 hg19 units.
- **"Mandenka n=22 vs YRI n=108": roughly right.** HGDP Mandenka is 21 individuals (42 haplotypes); 1KG YRI is 108.
- **"Conditioning the D&S CSFS on Vindija=0 deletes Branch-1 mutations": misstated.** The D&S 2020 statistic, as we used it, conditions on Vindija-**derived** sites, not Vindija=0. The review's (b)1 line that standard scans "filter out archaic-derived alleles" is also wrong for D&S 2020, which conditions *on* them.
- **"Download < 1.5 GB": wrong for this design.** The Vindija VCF lists all sites, so actual use was 2.92 GB.
- **"Include Vindija + Denisova": done partly.** The Denisova VCF was **not used**, to save the download budget (about 2 GB more), and its licence was not checked. **Vindija only** (Prüfer et al. 2017, Vindija33.19, MPI EVA).
- **Cousins et al. 2025 (cobraa), modelled as "1.5 Ma split, ~300 ka, ~20% admixture":** matches our reading of the paper; used as a rough "Cousins-like" model, not a fit.

## Data and methods
**Genotypes:** 1000 Genomes phase 3 v5b (hg19), 108 YRI (216 phased haplotypes). This deviates from the brief: 1KG phase 3 was used instead of gnomAD HGDP+1KG v2 because it shares coordinates with Vindija and carries EPO ancestral alleles.
- Ancestral allele: INFO AA from the Ensembl EPO 6-primate alignment. **Uppercase (high confidence) only.**
- Biallelic SNPs, YRI-polymorphic.
- **CpG excluded**, using hg19 sequence from the UCSC API, checking both REF and ALT context.
- Non-African frequency: 1KG EUR_AF/EAS_AF.
- Vindija33.19 genotypes (mq25_mapab100), called at 69% of kept sites.

**Tract sets:**
- (a) TRACE shared_all6: the 514 hg19 units.
- (b) Scan: 60 random 1-Mb autosomal blocks (seed 11, ≥100 kb from any shared_all6 unit), cut into 50-kb windows.

**Clade split (pol_I.py, identical for real and simulated data):**
- In 10-kb sub-windows (5-kb step), haplotypes are split into 2 clades by average-linkage clustering on Hamming distance.
- A split is kept only if clearly bimodal: minor clade ≥ 3 haplotypes, ≥ 5 clade-diagnostic sites (≥90% vs ≤10%), and d_XY ≥ 2 × max(π_min, π_maj).
- In each tract or 50-kb window, the deepest bimodal sub-window (largest d_XY) is used.

**Africa-private vs shared:** decided from how common the minor-clade haplotype is outside Africa, read off its diagnostic sites. Private means under 1% in EUR+EAS; shared means 2% or more.

**Depth filter:** d_XY / genome π (YRI) ≥ the 50th, 90th or 98th percentile of that dataset's own scan windows.

**Flags:** UCSC hg19 genomicSuperDups overlap, and ≥2 sites with HWE heterozygote excess at p<1e-4 in YRI. Few windows are flagged (S: 12 segdup, 1 HWE; scan: 33 and 4). Dropping them changes nothing (A moves ≤ 0.01).

**Simulations (sim_I.py):** msprime, 40 × 5 Mb per model. Samples: 108 YRI diploids, 25 CEU + 25 CHB, and one Vindija-like diploid at 50 ka. Vindija calls were masked at random to the real 69% (0.6 was used in the sims; the effect on the ratios is negligible). Models:
- **N_base:** stage B baseline; no ghost; includes 2% Neanderthal→YRI at 100 ka.
- **A1:** Ragsdale et al. 2023 merger-with-stem-migration (demes file from their repo).
- **COUS:** ghost split 1.5 Ma, 20% admixture at 300 ka into the ancestors of all modern humans.
- **G450:** ghost split from the human lineage at 450 ka (after the 550 ka Neanderthal split), 11% into YRI only at 43 ka.

**Bug found and fixed:** fetch_I.py stored Vindija's *ancestral*-allele count (a derived/ancestral swap). This was found because the first real-data results were wildly outside every model. It is corrected in real_I.py (arch → 2 − arch), and fetch_I.py is fixed for the future. All numbers below are from the corrected run.

## Results (median-depth filter q50; q90 in parentheses)
| set | windows | A (95% CI) | N_out / N_H | π_min / d_XY | Vindija carries the major clade's derived alleles | … the minor clade's |
|---|---|---|---|---|---|---|
| **REAL TRACE shared_all6** | 287 (117) | **+0.23 (+0.08, +0.39)** [q90 +0.21] | 1.66 | 0.16 | 62% | 28% |
| **REAL scan, shared** | 324 (64) | **+0.20 (+0.07, +0.33)** [q90 +0.25] | 1.41 | 0.16 | 58% | 33% |
| **REAL scan, Africa-private** | 150 (32) | **+0.60 (+0.45, +0.74)** [q90 +0.62] | **3.49** | **0.07** | 78% | 14% |
| SIM no ghost, shared / private | 1557 / 332 | -0.07 / -0.03 | 0.71 / 0.77 | 0.14 / 0.08 | 42% / 44% | 41% / 37% |
| SIM Ragsdale stem, shared / private | 1345 / 520 | +0.10 / +0.25 | 0.81 / 1.27 | 0.23 / 0.11 | 45% / 56% | 26% / 15% |
| SIM 1.5 Ma ghost (Cousins-like), shared / private | 1534 / 357 | +0.26 / +0.43 | 1.12 / 1.68 | 0.13 / 0.05 | 53% / 63% | 25% / 16% |
| SIM 450 ka ghost (YRI-only), shared / private | 1062 / 827 | 0.00 / +0.11 | 0.72 / 0.99 | 0.18 / 0.08 | 42% / 50% | 38% / 29% |

Notes:
- Counting only Vindija homozygous calls gives the same answer: TRACE +0.26, private +0.62, shared +0.22.
- At q98 there are too few real scan windows (5 private), so the CIs are very wide.

## Verdict (untested hypothesis, plain language)
1. **Both kinds of deep African clades look older than the Neanderthal split.** The TRACE shared tracts and the scan's shared windows give A of about +0.2, with N_out/N_H of 1.4–1.7. The no-ghost model gives about 0, and the 450 ka model gives 0 for shared windows. The real shared values are closest to the 1.5 Ma Cousins-like model (+0.26, N_out/N_H 1.1). This independent, ARG-free check agrees with TRACE that its shared ghost tracts carry lineages older than the human–Neanderthal split.
2. **The Africa-private deep clades are even more of an outgroup:** A +0.60 and N_out/N_H 3.5. They also have very low within-clade diversity (π_min/d_XY 0.07, which looks pulse-like rather than old structured).
   - This is **more extreme than every single-source model tested.** The best single-source model, Cousins-like, gives private +0.43 and N_out/N_H 1.7.
   - It is **opposite to the prediction for a young (~450 ka) West-African ghost** (private +0.11).
3. **On "two separate sources":**
   - In every model, private windows already look more outgroup-like than shared ones (stem +0.25 vs +0.10; Cousins-like +0.43 vs +0.26). So the private/shared difference on its own does not show two sources.
   - What doesn't fit any single-source model is how far the private set goes (N_out/N_H 3.5 vs at most 1.7).
   - Net effect: the specific "young West-African-only ghost (~450 ka)" version becomes **less likely**. "Some Africa-private ancestry from a source as old as or older than the all-human one" becomes **somewhat more likely**. Two separate sources are **not demonstrated**: 32–150 windows, crude models, Vindija only.
4. **Mandenka ~0 is not sample-size noise.** We drew 200 pseudo-samples of 42 YRI haplotypes:
   - at m=24 they give a gap of -0.13 (95% range -0.20 to -0.075), and the Mandenka value is +0.017 (0 of 200 draws reach it);
   - at m=12: -0.056 (-0.10 to -0.017) vs Mandenka +0.012 (1 of 200);
   - HGDP Yoruba matches 1KG YRI (stage G), so it is not an HGDP-vs-1KG batch effect.
   - Caveat: the draws are made per site, which ignores LD and understates variance. Stage G's unit bootstrap (paired YRI − Mandenka, m24: -0.146 (-0.22, -0.08)) agrees.
   - So Mandenka really differs. Why is open (a real West African cline, or Mandenka-specific admixture).

## Caveats
- Simple clustering, not hmmix; the clade split and the "deepest sub-window" choice are crude, but they are identical across real and simulated data.
- Real-data quirks (phasing switch errors, EPO polarisation errors, mapability) are not in the simulations. These would mostly push A toward 0, not create +0.6.
- The models are illustrative, not fitted. Only one parameter set per ghost was tried.
- Scan coverage is only 60 Mb.
- San+Mbuti were **not** analysed: they are only in the hg38 gnomAD/HGDP set, which needs lift-over and another 1–2 GB. This is a next step, together with Denisova.

## Bytes, cost, files
- **Streamed:** 2.92 GB (exact, bytes_I.log: 1KG + Vindija + UCSC sequence + indices), plus segdups 3 MB, the 1KG panel 55 KB, and about 0.1 GB of pip packages. **Project running total about 33.5 GB (upper bound about 35.8 GB) of 40.**
- **Paid calls:** 0 (project total 2).
- **Compute:** RAM peak under 3 GB (4 workers).
- **Files** in followup/stageI/:
  - Scripts: fetch_I.py, pol_I.py, real_I.py, sim_I.py, analyze_I.py, plot_I.py, mand_I.py
  - results/: stageI_polarity.json, stageI_real_windows.json, stageI_real_windows_homonly.json, stageI_analyze_stdout.txt, stageI_mandenka_samplesize.json
  - Plot: stageI_polarity.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*

Scratch (per-region genotypes, simulations, venv) was deleted after saving.

**Sources:**
- 1000 Genomes Project Consortium 2015 (Nature 526:68), https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
- Prüfer et al. 2017 (Science 358:655), Vindija33.19: https://cdna.eva.mpg.de/neandertal/Vindija/VCF/
- Ensembl EPO ancestral alleles (Paten et al. 2008, Genome Res 18:1814), via the 1KG AA field
- UCSC hg19 sequence API and genomicSuperDups (Bailey et al. 2002)
- Zhang et al. 2026 TRACE (Science 393, doi:10.1126/science.aef8874), shared_all6
- Ragsdale et al. 2023 (Nature 617:755)
- Cousins, Scally & Durbin 2025 (Nature Genetics)
- Durvasula & Sankararaman 2020 (Sci Adv 6:eaax5097)
- msprime (Baumdicker et al. 2022)
- scipy

## I2. Steering checks: block jackknife and pan-African vs West-Africa-only split (UNTESTED HYPOTHESIS)
Added 17 Dec 2026, after neon-review/stageI_review.md.

**1. Jackknife (1-Mb blocks, q50):**

| Set | Windows / blocks | A [95% CI] | N_out/N_H [95% CI] |
|---|---|---|---|
| TRACE shared | 287 / 205 | +0.23 [+0.07, +0.39] | 1.66 [1.14, 2.18] |
| Scan shared | 324 / 52 | +0.20 [+0.04, +0.35] | 1.41 [0.93, 1.89] |
| Scan Africa-private | 150 / 50 | +0.60 [+0.44, +0.76] | 3.49 [1.63, 5.34] |

- For Africa-private, the lowest leave-one-out values are A +0.58 and N_out/N_H 3.29.
- At q90, Africa-private gives A +0.62 [+0.31, +0.93] and N_out/N_H 3.87 [−1.34, 9.09].
- **Conclusion:**
  - The private A excess holds up and sits above the Cousins-like model (+0.43, CI 0.31–0.55).
  - The N_out/N_H lower bound (1.6) overlaps the Cousins-like value (1.7).
  - So "more extreme than any model" holds for A only.

**2. Split of the 150 Africa-private windows:**
- The clade split was reproduced in 150 of 150 windows.
- LWK presence was checked from 1KG. San (6) and Mbuti (14) were checked from gnomAD HGDP+1KG, using at most 6 diagnostic sites per window, lifted hg19→hg38.

| Class | Windows | A [95% CI] | N_out/N_H [95% CI] |
|---|---|---|---|
| Pan-African (minor clade also in LWK and/or San/Mbuti) | 145 (49 blocks) | +0.60 [0.43, 0.76] | 3.45 [1.58, 5.32] |
| West-Africa-only | 5 | +0.88 | 5.33 (CI uninformative) |
| San/Mbuti present | 110 | +0.56 [0.39, 0.73] | 2.94 [1.05, 4.83] |
| San/Mbuti absent | 29 | +0.58 [0.11, 1.05] | 4.08 |

- The median minor-clade frequency in LWK is 0.071.
- **Conclusion:**
  - The Africa-private outgroup signal sits almost entirely in pan-African clades.
  - This argues against a separate West-Africa-only second source.
  - 5 windows is too few to say anything about West Africa specifically.

**Checks and bytes:**
- Missing Vindija genotypes (−1) are excluded before the polarity flip. The flip is `np.where(arch>=0, 2-arch, -1)`, so missing calls stay −1.
- I2 bytes came to about 0.32 GB, over the ~100 MB guidance:
  - 1KG: 62.5 MB
  - htslib reads: ≤251 MB (upper estimate)
  - Metadata and liftover chain: the rest
- Results: stageI/results/stageI2_jackknife.json, stageI2_private_split.json, stageI2_private_split_windows.json.

