# Stage Z2: "luck vs. ancient mixing" simulation for the chr10 Denisovan-like stretch

Date: 17 Dec 2026 (finished about 4:45 PM ET). Status: DONE (1% mixing runs done; 2% mixing and ghost-donor runs were stopped to finish on time, see Limits).
**Everything here is an untested hypothesis.** These are simple textbook models, not fitted to real data.
Code: `followup/stageZ2/` (simlib.py, run_all.py, plot_Z2.py, run_all.log). Results: `followup/stageZ2/results/*.json` (18 files). Plot: [../figures/supporting/stageZ2_luck_sim.png](../figures/supporting/stageZ2_luck_sim.png).

## Question
Stage T found a 34-kb haplotype class "D" at chr10:66.42-66.46 Mb (hg19): about 13% of African haplotypes, 0 of 2,992 European/East Asian/South Asian, and as close to the Altai Denisovan as D copies are to each other (2.2 vs 2.1 differences per 10 kb, a lower-bound count). Local recombination 0.52 cM/Mb. Could plain ancient leftover sharing (incomplete lineage sorting, ILS) from before the 600-800 ka split make this, or does it need ancient mixing?

## What counted as a "look-alike" stretch in the simulation
A 34-kb window where, using simulated mutations: (a) at least 10% of 100 African haplotypes have 10 or fewer differences from the Denisovan (3.0 per 10 kb); (b) none of 1,000 out-of-Africa haplotypes do. A tighter version uses 7 or fewer (2.2 per 10 kb, the measured value). Windows slide every 17 kb.

## Model (msprime 1.4.5 coalescent, free, 2 CPU threads)
- Populations: Africa (Ne = ancestral Ne), out-of-Africa (split 60 ka, Ne 2,000 until 25 ka, then growth to 20,000), Neanderthal (Ne 3,000), Denisovan (Ne 5,000), Neanderthal-Denisovan ancestor (Ne 5,000, split 430 ka), shared ancestor (Ne = ancestral Ne).
- Altai Denisovan sampled at 70 ka (120 ka as a check). Mutation 1.25e-8 per bp per generation (1.0e-8 and 1.5e-8 as checks). No selection, no other gene flow.
- Luck-only grid: split 600 or 750 ka x ancestral Ne 10,000 or 25,000 x generation 25 or 29 years; middle model 650 ka, Ne 15,000, 29 years. 1,000 Mb simulated per luck model.
- Mixing: a Denisovan-population pulse of 1% into Africa at 250, 150, 100 or 50 ka (650 ka middle model). 600 Mb per mixing model.
- Method detail: genealogies screened by expected distance to the Denisovan; windows that could pass got 12-50 rounds of real mutation simulation, so shared mutations among related copies are handled correctly.
- Sanity check: simulated average African-to-Denisovan difference 12.8 per 10 kb in the middle model, in line with genome-wide observations.

## Results (expected number across ~2.8 Gb, at 0.52 cM/Mb everywhere; per-window probability in brackets; +/- = standard error)
| Model | <=3.0 per 10 kb | <=2.2 per 10 kb |
|---|---|---|
| Luck, middle (650 ka, Ne 15k, 29 y) | **18.5 +/- 1.5** (2.25e-4) | **1.1 +/- 0.3** |
| Luck, 600 ka, Ne 10k, 25 y / 29 y | 26.8 / 93.9 | 2.2 / 10.8 |
| Luck, 600 ka, Ne 25k, 25 y / 29 y | 2.6 / 10.9 | 0.4 / 0.7 |
| Luck, 750 ka, Ne 10k, 25 y / 29 y | 0.7 / 7.1 | 0.0 / 0.2 |
| Luck, 750 ka, Ne 25k, 25 y / 29 y | 0.0 / 0.6 | 0.0 / 0.0 |
| Luck, middle, Altai age 120 ka | 25.4 | 1.8 |
| Luck, middle, mutation 1.0e-8 / 1.5e-8 | 159 / 2.6 | 19.8 / 0.0 |
| **Mixing 1%, 250 ka** | **203 +/- 27** (2.5e-3) | 79 |
| **Mixing 1%, 150 ka** | **401 +/- 67** | 222 |
| **Mixing 1%, 100 ka** | **613 +/- 83** | 399 |
| **Mixing 1%, 50 ka** | **797 +/- 150** | 570 |

Recombination check (luck, middle model, whole genome at that rate): 0.25 cM/Mb **65**; 0.52 cM/Mb **18.5**; 1.0 cM/Mb **2.7** (close to the genome average of about 1.2 cM/Mb, so the genome-average figure is roughly 2-3). A real genome mixes slow and fast regions, so a rough real-genome luck figure is on the order of 5-30 in the middle model (not simulated directly).

Extra strict check: requiring the ordinary African copies also to sit far from the Denisovan (17+ per 10 kb, as at chr10, where it is 28) gives about 0 by luck in nearly all models (max 1.4 at 0.25 cM/Mb) and about 9-61 under 1% mixing. The simulation does not model locus-to-locus mutation-rate differences, so this check overstates how rare the pattern is and is shown only as context.

## Verdict (untested hypothesis)
1. **Luck alone can make a few stretches like this.** With the ≤3 per 10 kb definition, the expected number across the genome is between about 0 and 94, around 19 in the middle model. Asked whether to expect 0.001, 1-5 or 50 of them: the answer is **about 1 to a few tens**, not 0.001. So one chr10 stretch on its own is **not** strong evidence for ancient mixing.
2. **Using the measured closeness (2.2 per 10 kb), luck gets rarer**: about 1 expected genome-wide in the middle model (0 to 11 across models). Since 2.2 is a lower-bound count, the true closeness is probably somewhat looser, which helps luck.
3. **Even a 1% ancient mixing pulse would make hundreds** (about 200-800, depending on timing).
4. **The deciding test is the count in real genomes.** A few look-alike stretches fit luck; dozens to hundreds with the same signature (African-only, very close to the Denisovan) would favor mixing. Stage T already found two more Denisovan-like African classes (chr1:153.47, chr10:122.42), which is consistent with either reading so far.

## Limits
Neutral models only (no balancing selection, which could keep old stretches longer); one uniform recombination rate per run; one Denisovan genome; simplified out-of-Africa history; 100 African and 1,000 non-African simulated haplotypes (real data: 1,322 and 2,992). The 2% pulse runs and the ghost-donor runs were stopped before finishing (an early 20-Mb trial of a 2% pulse at 150 ka gave roughly 485, noisy). Monte Carlo error is shown where available. Nothing sent to Gemini; no paid calls; no data downloaded (only the msprime package, about 31 MB, since removed).

## Sources
- Baumdicker et al. 2022, Genetics 220:iyab229 (msprime 1.x); Kelleher et al. 2016, PLoS Comput Biol 12:e1004842 (tskit).
- Prüfer et al. 2014, Nature 505:43-49; Meyer et al. 2012, Science 338:222-226 (Denisovan and Neanderthal split times, population sizes).
- Gravel et al. 2011, PNAS 108:11983 (out-of-Africa bottleneck sizes, simplified).
- Kong et al. 2002, Nat Genet 31:241 (deCODE recombination map; 0.52 cM/Mb at the locus via Stage T).
- Durvasula & Sankararaman 2020, Sci Adv 6:eaax5097; Zhang et al. 2026, TRACE, Science 393, doi:10.1126/science.aef8874 (corrected 11 Sep 2026).
- Stage T of this project (README_stageT_chr10_locus.md) for the observed numbers.
