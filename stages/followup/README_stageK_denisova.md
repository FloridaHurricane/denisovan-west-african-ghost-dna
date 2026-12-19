# Stage K: Denisovan cross-check of tonight's results (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 02:40–03:25 ET, on the shared box. Everything here is exploratory work on an **untested hypothesis**: that West African genomes carry DNA from an unsampled archaic "ghost group", where "ghost group" means an unsampled lineage, not a named species. Free tools only. Paid or AI Studio calls: 0.

**Question.** Do tonight's results still hold when the archaic reference is a non-Neanderthal? Swapping in the Denisovan rules out Vindija-specific artifacts, including gene flow from early modern humans into Neanderthals.

## Data and licence
- **Altai Denisovan high-coverage genome** (Meyer et al. 2012, Science 338:222; Denisova 3).
  - Used the 2017 snpAD re-call from Prüfer et al. 2017 (Science 358:655). It uses the same pipeline and filters as the Vindija33.19 calls used all along (MQ≥25, Heng Li 35-mer mappability), on hg19.
  - Files: https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr{N}_mq25_mapab100.vcf.gz with .tbi; directory README at …/VCF/README.
- **Terms:**
  - MPI-EVA's Denisovan genome page (https://www.eva.mpg.de/genetics/genome-projects/denisova/) says: "This data is freely available without passwords" and "The Denisova Genome Consortium have released for public use the raw sequence data, alignments and genotype calls … When using this genome data please cite [Meyer et al. 2012]."
  - The raw reads are also public at ENA PRJEB3092.
  - This is an open public release with a citation request. It is not a formal CC licence, but it is the same terms as the Vindija data used before.
- **Human data:**
  - 1000 Genomes phase 3 v5b, YRI haplotypes, with EPO ancestral alleles. The 1000 Genomes Project Consortium 2015, Nature 526:68.
  - Stage H 1KG sites table (AFR allele counts).
  - Stage E/H bins, units and controls.
  - Stage J hmmix calls.
- **Bytes this stage: exactly 2.000 GB** (bytes_K.log). The 2.0 GB cap stopped the control-pool stream.

| Part | GB |
|---|---|
| Denisova over the stage I windows | 0.448 |
| Denisova over the stage E pieces | 1.131 |
| 1KG over the stage I windows | 0.406 |
| tabix indexes | 0.008 |
| UCSC hg19 sequence | 0.008 |

## What was run
**(a) D&S-style gap** (stage H design, hlib.py):
- 514 TRACE shared_all6 units vs K=10 matched controls.
- Frequencies are 1KG AFR (1,322 haplotypes) projected to 100. Statistic: excess = mean of bins >80% (below 100%) ÷ mean of bins 20–80%; gap = shared minus controls. 2,000 bootstraps over units.
- The filter is one of: Denisova-derived (1 hom / 0.5 het); Vindija-derived, recomputed the same way for a like-for-like comparison; both derived; Denisova-derived but not Vindija-derived; or none ("unfiltered", all derived alleles).
- Controls were matched on Vindija covariates and, separately, on Denisova covariates (call rate, derived density).
- Byte limit: all 396 S pieces were streamed, but only 79 of 233 random control pieces (20.3 Mb, seeded random order).

**(b) Stage I polarity:**
- Same 780 q50 sub-windows. 1KG re-streamed. The clade split was reproduced in 776 of 779 windows.
- CpG sites dropped. Missing Denisova genotypes (−1) excluded. Denisova call rate at kept sites: 0.667.
- 1-Mb block jackknife.
- msprime calibration (sim_K.py; seeds = md5 of the model name, reproducible):
  - The 4 stage I models, 40 × 5 Mb each.
  - A Denisovan-like sample was added: split from the Neanderthal lineage at 420 ka, Ne 2,500, sampled at 70 ka.
  - In the Gravel-based models the Neanderthal lineage receives 2% modern-human gene flow at 100 ka; the Denisovan does not.

**(c) Denisova alleles vs hmmix calls:**
- Share of derived variants where Denisova carries the derived allele, in 1-kb bins grouped by how many of the 40 stage J haplotypes carry an hmmix call there.
- Uses stage E pieces on chr15/16/20/21, for all derived variants and for Africa-only derived variants (absent from all 1KG non-Africans).

## Results
**(a) Gap (95% CI); controls matched on Denisova covariates (Vindija covariates give the same within 0.04):**

| Filter | Gap |
|---|---|
| Unfiltered, all derived | −0.06 (−0.15, +0.03) |
| Vindija-derived (AFR) | **−0.33 (−0.63, −0.02)** |
| Denisova-derived | **−0.19 (−0.47, +0.11)** |
| Both derived | −0.41 (−0.79, +0.01) |
| Denisova-derived, not Vindija-derived | **+0.09 (−0.11, +0.31)** |

- Denisova-derived alleles per called site are enriched ×1.34 in TRACE shared tracts vs controls. The Vindija figure in stage H was ×1.3.

**(b) Polarity, real data, q50:**

| Set | Windows | Denisova A [95% CI] | Denisova N_out/N_H | Vindija A | Vindija N_out/N_H | Vindija − Denisova, A [CI] |
|---|---|---|---|---|---|---|
| TRACE shared_all6 | 286 | **+0.34 [+0.17, +0.51]** | 2.00 [1.31, 2.70] | +0.23 | 1.65 | −0.11 [−0.22, −0.01] |
| Scan shared | 324 | +0.18 [+0.03, +0.33] | 1.24 [0.88, 1.61] | +0.20 | 1.41 | +0.01 [−0.16, +0.18] |
| Scan Africa-private | 150 | **+0.34 [+0.13, +0.55]** | **1.88 [1.05, 2.72]** | +0.60 | 3.49 | **+0.26 [+0.02, +0.50]** |
| Private, pan-African | 145 | +0.33 [+0.11, +0.54] | 1.82 [1.01, 2.63] | +0.60 | 3.45 | +0.27 [+0.02, +0.52] |
| Private, West-Africa-only | 5 | +0.89 | 18 (1 N_H site) | +0.88 | 5.33 | too few windows |

**(b) Simulations, Denisovan reference** (the Vindija reference matches within 0.05 in every model):

| Model | Shared A / N_out/N_H | Private A / N_out/N_H |
|---|---|---|
| No ghost group | +0.00 / 0.65 | +0.04 / 0.76 |
| Ragsdale merger | +0.07 / 0.79 | +0.23 / 1.22 |
| Cousins-like | +0.29 / 1.04 | +0.45 / 1.39 |
| G450 | −0.01 / 0.69 | +0.07 / 0.87 |

**(c) hmmix calls (NA outgroup):**
- Denisova-derived share of all derived variants:
  - Outside calls: 5.4%
  - Bins covered by 1–2 / 3–5 / ≥6 haplotypes: 5.3% / 6.1% / 5.8%
  - So at most ×1.1.
- At Africa-only variants it is about 0.2–0.5% everywhere, and slightly *lower* inside calls (0.23% vs 0.49% outside, where n is small).
- The NA_LWK calls look the same.
- So hmmix calls are not Denisovan-like, just as stage J showed they are not Neanderthal-like.

## What it means (plain verdict)
- **The "outgroup" signal holds up, but the extra strength in the Africa-private windows does not.**
  - With the Denisovan, the minor African clade is still an outgroup to (major human clade + archaic) everywhere: A > 0, with CIs above 0.
  - But the Africa-private windows fall from A +0.60 / N_out/N_H 3.49 to **+0.34 / 1.88**. The paired drop (+0.26, CI +0.02 to +0.50) is significant.
  - Simulations give the same answer with either archaic. So the extra Vindija signal in Africa-private windows looks **Vindija-specific**.
  - That fits gene flow from early modern humans into Neanderthals: Neanderthals would then carry the major human clade's derived alleles and inflate N_out. The 2% at 100 ka in the models is too little to show this, and older or larger flow (about 250–370 ka) has been proposed (Posth et al. 2017; Petr et al. 2020).
- **With the Denisovan, the Africa-private windows are no longer "more extreme than any model".**
  - Their A (+0.34) sits between the Ragsdale merger (+0.23) and Cousins-like (+0.45) models, and both are inside the CI.
  - TRACE shared tracts (+0.34) look like the Cousins-like shared value (+0.29).
  - So, with Denisova, the TRACE shared windows and the Africa-private windows show **the same outgroup strength**.
- **The D&S-style gap is weaker with the Denisovan** (−0.19, CI crosses 0).
  - The gap sits in alleles that **both** archaics carry (−0.41) and vanishes at Denisova-only alleles (+0.09).
  - The ×1.34 Denisova-allele enrichment in shared tracts matches the Vindija ×1.3.
  - So the gap is not purely a Vindija artifact. It is tied to old alleles that both archaics carry, which is what deep structure or old ghost ancestry would leave.
- **On "the 2020 and 2026 signals are the same line vs separate lines": a single line became MORE likely.**
  - The one piece that set the Africa-private signal apart, its stronger outgroup polarity, shrinks to the TRACE-shared level once Neanderthal-specific history is removed.
  - The D&S-type gap lives in alleles that both archaics carry, which are the same deep-shared alleles that make TRACE tracts look old.
  - This is still an untested hypothesis. It does not rule out two lines.

## Caveats
- Only 20 Mb of the control pool was streamed for (a), against 60 Mb in stage E, so the CIs are wider.
- In (a), "not Vindija-derived" includes sites where Vindija has no call.
- The West-Africa-only set (5 windows) is too small to say anything.
- The Denisovan branch in the simulations (420 ka split, 70 ka sample, no Denisovan gene flow in or out) is a rough sketch, not a fit.
- The hmmix comparison is by bin coverage, not haplotype by haplotype.

## Files
- **Code:** stageK/{est_K,fetch_K,sim_K,analyze_K_pol,diff_K,analyze_K_gap,plot_K}.py
- **Results:** stageK/results/stageK_polarity_denisova.json, stageK_polarity_vin_minus_den.json, stageK_gap_hmmix_denisova.json; byte log stageK/bytes_K.log
- **Plot:** [../figures/supporting/stageK_denisova.png](../figures/supporting/stageK_denisova.png)

## Sources
- Meyer M et al. 2012. Science 338:222.
- Prüfer K et al. 2017. Science 358:655 (snpAD re-call; Vindija33.19).
- The 1000 Genomes Project Consortium 2015. Nature 526:68.
- Paten B et al. 2008. Genome Res 18:1814 (EPO).
- Durvasula A & Sankararaman S 2020. Sci Adv 6:eaax5097.
- Zhang et al. 2026. Science 393 (TRACE; under review at the time of writing).
- Skov L et al. 2018. PLoS Genet 14:e1007641 (hmmix).
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025 (structured ancestry).
- Kelleher J et al. 2016 and Baumdicker F et al. 2022 (msprime).
- Kuhlwilm M et al. 2016. Nature 530:429.
- Posth C et al. 2017. Nat Commun 8:16046.
- Petr M et al. 2020. Science 369:1653.
