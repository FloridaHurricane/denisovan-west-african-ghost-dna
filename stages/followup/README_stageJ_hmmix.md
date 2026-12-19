# Stage J: hmmix as an independent caller in West African genomes (UNTESTED HYPOTHESIS)

Everything here is exploratory work on an **untested hypothesis**: that West African genomes carry DNA from an unsampled archaic "ghost group", possibly from two separate sources (one shared by all humans, one more local). A "ghost group" means an unsampled lineage. It does not mean a named species. Run 17 Dec 2026 (ET) on the shared box. Free tools only. Paid/AI Studio calls: 0.

## What was run
- **Caller:** hmmix 0.9.2 (Skov et al. 2018), haploid mode, train then decode. A call is kept when state = Archaic and mean posterior ≥ 0.9.
- **Targets:** 10 YRI and 10 GWD (Gambian Mandinka) from 1000 Genomes phase 3, which gives 40 haplotypes. These are the first 10 of each population in panel order.
- **Region:** chr15, 16, 20 and 21, which hold the most stage I windows and TRACE units. Callable length is 242.7 Mb (1KG strict mask).
- **Two outgroups:**
  - **NA:** derived alleles seen in any of 1,006 EUR+EAS individuals. This is the standard hmmix setup, pointed at Africans.
  - **NA_LWK:** NA plus 99 LWK, so pan-African variation is also removed.
- **Ancestral allele:** Ensembl EPO (1KG INFO AA).
- **Mutation-rate file:** outgroup-variant density per 1 Mb.
- **Calibration:** msprime, using the same 4 stage I models (N_base, A1 Ragsdale 2023 merger, COUS Cousins-like, G450), 60 Mb each. The setup copies the real one: 10 YRI-like targets, 50 CEU + 50 CHB as outgroup, and one Vindija diploid. True ghost and Neanderthal tracts come from migration records.
- **Vindija check:** stream Vindija 33.19 genotypes over the merged NA calls on chr20/21, then compare with an equal length of random uncalled control sequence. Missing Vindija genotypes are dropped.

## Results
| Run | Mean % of callable genome per haplotype | Segments | Median length | Union of 20 people |
|---|---|---|---|---|
| NA, YRI | 11.6% (sd 0.9) | 7,742 | 54 kb | 76% |
| NA, GWD | 11.9% (sd 0.9) | 7,652 | 55 kb | 77% |
| NA_LWK, YRI | 1.86% (sd 0.4) | 787 | 87 kb | 29% |
| NA_LWK, GWD | 1.71% (sd 0.4) | 894 | 70 kb | 27% |

**Enrichment.** This is the mean number of called haplotypes in each window set divided by the genome-wide mean.

| Window set (n in region) | NA YRI | NA GWD | NA_LWK YRI | NA_LWK GWD |
|---|---|---|---|---|
| TRACE shared_all6 units (88) | 1.15 | 1.20 | 1.02 | 1.51 |
| Stage I scan, all (112) | 1.25 | 1.22 | 1.86 | 1.57 |
| Stage I Africa-private q50 (33) | 1.53 | 1.38 | 1.53 | 1.14 |
| Stage I shared q50 (33) | 1.16 | 0.94 | 1.52 | 1.50 |

All 33 Africa-private windows in this region are I2 "pan-African" windows. None of the 5 West-Africa-only windows fall on these chromosomes.

**msprime calibration (NA-type outgroup, simulated YRI):**

| Model | % called | Precision vs true ghost tracts | Recall | True ghost % | Vindija share of private variants, inside calls / outside |
|---|---|---|---|---|---|
| N_base (no ghost group) | 0.7% | n/a | n/a | 0 | 20.7% / 3.5% |
| A1 Ragsdale merger (no archaic pulse) | 8.6% | n/a (0 true) | n/a | 0 | 8.5% / 3.8% |
| COUS Cousins-like | 2.2% | 0.47 | 0.05 | 19.3% | 11.2% / 2.7% |
| G450 ghost pulse | 5.8% | 0.78 | 0.44 | 10.3% | 13.9% / 3.8% |

**Real Vindija check** (chr20, plus part of chr21 before the byte cap hit):
- Inside calls: 593 of 26,626 private variants carry the Vindija-derived allele (2.2%).
- Controls: 0 of 54. This control is far too small to use, because the 2.6 GB stage cap was reached.
- The 2.2% figure is at or below the "outside calls" baseline in every simulation (2.7–3.8%). So the real calls show **no Vindija enrichment**. They do not look Neanderthal-like, which is what you'd expect for African genomes.

## What it means (plain verdict)
- **hmmix cannot tell a ghost group apart from old structure inside Africa.**
  - The A1 merger model has no archaic pulse, yet hmmix still calls 8.6% of the genome.
  - The real NA run calls 11.6–11.9%, above every model. That's partly because real data has errors, recurrent mutations and more structure than the models do.
  - So the amount called is not evidence for a ghost group.
- **Calls lean mildly toward the candidate windows (1.1–1.9×).**
  - This is true for both TRACE shared windows and Africa-private windows.
  - The calls are spread out: 76% of the region is called in at least one of 20 people.
  - So the calls do not mark out a separate, distinct set of segments.
- **YRI and GWD look nearly the same,** both in fraction called and in enrichment. There is no extra Mandinka-specific signal.
- **"Two separate sources" became slightly less likely,** taken together with I2 (README_stageI_polarity.md section I2):
  - The Africa-private signal from stage I is pan-African.
  - hmmix does not pick out a separate West-African-only layer.
  - Its calls are not Neanderthal-like.
  - A single deep source or structure model, such as Ragsdale 2023 or a Cousins-like model, explains these results as well as two sources do.
  - This is still an untested hypothesis. Nothing here rules out two sources.

## Caveats
- Only 4 chromosomes, 20 individuals and 60 Mb of simulation per model.
- The simulated outgroup (100) is smaller than the real one (1,006).
- Simulation seeds came from Python `hash()`, so they can't be reproduced exactly.
- The Vindija control was cut short by the byte cap.
- The NA_LWK runs have no simulation calibration.
- The posterior cutoff 0.9 is the hmmix default and was not tuned.

## Downloads, RAM, files
- **Bytes this stage:**
  - stageJ log: 2.600 GB (1KG regions 1.750 GB; Vindija 0.850 GB)
  - I2 add-on: about 0.32 GB
  - Total: about 2.92 GB, under the 3 GB cap.
- **RAM:**
  - The fetch step with 5-Mb jobs peaked near 8.6 GB, over the 8 GB rule. It was killed and rerun as 1-Mb jobs.
  - hmmix with 4 workers ran about 7.3–7.8 GB. NA_LWK was rerun with 3 workers.
  - One box-wide reading showed 14.3 GB used at the end of the run. That number includes other agents' processes and may include a brief spike from mine.
- **Files:**
  - Code: stageJ/*.py
  - Results: stageJ/results/stageJ_real_segments_{NA,NA_LWK}.json, stageJ_hmmix.json, stageJ_vindija_check.json
  - Plot: [../figures/supporting/stageJ_hmmix.png](../figures/supporting/stageJ_hmmix.png)

## Sources
- Skov L et al. 2018. PLoS Genet 14:e1007641 (hmmix).
- 1000 Genomes Project Consortium 2015. Nature 526:68.
- Prüfer K et al. 2017. Science 358:655 (Vindija 33.19).
- Paten B et al. 2008. Genome Res 18:1814 (EPO ancestral alleles).
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025. Nat Genet (structured ancestry).
- Kelleher J et al. 2016 and Baumdicker F et al. 2022 (msprime).
- Durvasula A & Sankararaman S 2020. Sci Adv 6:eaax5097.
- Zhang et al. 2026. Science 393 (TRACE; under review at the time of writing).
- Koenig Z et al. 2024 (gnomAD HGDP+1KG) and Bergström A et al. 2020 Science 367 (HGDP), used for I2.
