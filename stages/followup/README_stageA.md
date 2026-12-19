# Stage A: realistic-error refit (Step 0) and TRACE tract lengths (Step 2), 16 Dec 2026 (ET)

**UNTESTED HYPOTHESIS work. Nothing here is a finding.** Simplified simulations of published models, not a reanalysis by the original authors. Free local Python only, no downloads, no Gemini.

## Step 0: checkpoint 3 refit with ancestral-allele and archaic-genotype error
### What D&S 2020 actually say (verified in the supplement, SI section S1.1, Table S2, S4.1)
Source: Durvasula & Sankararaman 2020, Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097; supplement PDF https://web.cs.ucla.edu/~sriram/pdf/durvasula.sa.2020.si.pdf (the journal and Europe PMC copies returned 403/500 today).
- They added ancestral misidentification (e1) and archaic genotyping error (e2) to their **no-ghost baseline** (Prüfer 2017 model) over a grid {0, 3, 15, 30}%. The best fit **for that baseline** needed **e1 = 15%, e2 = 3%**. They state this is **far above realistic values** (EPO ancestral error under 1%, Paten 2008; Vindija contamination 0.6%, Prüfer 2017; Vindija discordance 4.3e-7), so errors **cannot** explain the U-shape. Even then the error baseline is much worse than their ghost model (Delta LL = -1,462).
- So 15% / 3% are not "realistic error rates"; they are the rates a no-ghost model would need. Their ABC (S4.1) also found e1 about 10-15% and e2 about 2-7% inside their ghost-type model, i.e. the paper itself fits large error alongside introgression. Debated point.
- The SI does not give the exact per-site mechanism (it says only "added"). I used the natural reading and tried two archaic-error variants (see below). Values were locked, not tuned.

### Method
Re-used the kept per-replicate joint tables (derived count in 100 YRI chromosomes x derived count in 2 Vindija alleles), so the errors are applied analytically and exactly in expectation: archaic error (allele-flip, or genotype-replacement variant), then polarity flip with probability e1 (k -> 100-k, a -> 2-a). Fit metric identical to checkpoint 3 (multinomial log-likelihood, bootstrap over replicates, chi-square-like with replicate p). New simulations (msprime 1.4.5, same sim.py): 5 new low-fraction ghost grid points (f = 0.25%, 0.5%, 0.75% at split 360 and 625 ka) and structure / no-ghost variants, 200 replicates each (2,600 runs, ~47 min); front-runner tables re-used. Scenarios: **E0** no error; **LIT** 1% / 0.6% (published estimates); **DS15** 15% / 3% (allele and genotype variants). Code: step0.py, step0_diag.py (replicate counts and break-even scan, 20-50 reps), sim/ (replicates). Results: results/step0_summary_final.json, step0_fits_final.csv.

### Results (best model of each family; 200 replicates each; observed high-frequency excess 1.48)
| Scenario | Best ghost (hi-freq excess) | Delta LL no-ghost vs best ghost (95% CI) | Delta LL structure vs best ghost (95% CI) | Overall winner |
|---|---|---|---|---|
| E0 none | split 625 ka, f 1% (1.39) | -634 (-656, -616) | -361 (-379, -344) | ghost (as in checkpoint 3) |
| **LIT 1% / 0.6%** | split 360 ka, f **0.25%** (1.42) | **-12.6 (-25, +0.1)** | **-16 (-29, -6)** | ghost, but ties with no-ghost |
| DS15 15% / 3% (allele) | f 0.25% (4.57) | +81 (no-ghost wins) | -991 | no-ghost; **every model overshoots (excess 4.5-5.1 vs 1.48), p_boot at floor** |
| DS15 (genotype variant) | f 0.25% (4.64) | +61 | -1086 | same |
- **Does ghost still beat structure and no-ghost? Not decisively.** With published-size errors (LIT) the no-ghost model fits within 12.6 log-likelihood units of the best ghost (interval touches zero), and its chi-square-like p is 0.26 (acceptable, same as the ghost's 0.24). The deep-structure model is 16 units behind (p 0.025). The ghost's apparent win in checkpoint 3 depended on assuming **zero** error.
- Sensitivity to error is steep: 20-50-replicate scans show the no-ghost model reaches the observed excess at e1 about 1.4% alone, and the best ghost needs only about 0.25% (it overshoots above that). The best ghost fraction **drops to the bottom of the grid (0.25%)** under LIT, with timing undetermined (360 vs 625 ka differ by 5 log-lik units).
- At D&S's 15% / 3% our simulations do **not** reproduce their good fit (excess about 4.5 instead of 1.48), for every model. So either their error mechanism differs from ours (not specified in the SI), or their baseline differs (e.g. Vindija conditioning, ascertainment). I could not resolve this; it is a limit of the replication, not evidence either way.
- Plot: [../figures/supporting/step0_csfs_error_fits.png](../figures/supporting/step0_csfs_error_fits.png).

**Plain verdict:** with realistic error, ghost, no-ghost and structure are no longer clearly separable (ghost still nominally best, 13-16 units, far smaller than the 360-660 units without error). The checkpoint-3 "ghost favored" verdict should be downgraded to "error-sensitive / inconclusive". Untested hypothesis. Caveat: 1% / 0.6% are literature upper-ish values for the ancestral sequence and contamination; real error is not uniform across sites (CpG, low-mappability), which a uniform flip does not capture.

## Step 2: cross-population TRACE ghost tracts
Data: Zhang et al. 2026, Science 393:eaef8874, doi:10.1126/science.aef8874; Zenodo 10.5281/zenodo.19685110 (CC-BY-4.0); local filtered tables in ../overlap/trace_filtered/ (t15000 tables, assign_label Ghost). **Limitation:** the local copy kept only length in **bp**, not length(cM), and not the t1s/t2s branch-time columns. **Branch-age (introgression-time) comparison was therefore NOT done**; it would need re-streaming the 1.76 GB tarball (a download, not allowed in this stage). Tract length in bp ignores recombination-rate variation.
All TRACE tracts have a hard minimum of 50 kb, so I compare the mean length **above 50 kb** ("excess"), with individual-level bootstrap CIs. Code: step2/observed.py, sim_tracts.py, sim_withinYRI.py, calibrate.py.

### Observed (Ghost-labelled tracts; excess above 50 kb)
| Pop | tracts | excess kb (95% CI) | share >200 kb | Neanderthal tracts excess |
|---|---|---|---|---|
| YRI (West Africa) | 63,899 | **29.0 (28.8-29.3)** | 1.32% | 37.0 |
| LWK (other Africa) | 45,599 | **26.8 (26.5-27.2)** | 1.19% | 43.0 |
| EUR | 31,232 | 25.5 | 1.38% | 67.1 |
| EAS | 36,895 | 25.7 | 0.86% | 60.9 |
| SAS | 28,700 | 25.5 | 0.92% | 63.3 |
| OCN (Oceania) | 14,091 | 21.6 | 0.62% | 53.5 |
- YRI / pooled non-African = **1.16** (1.15-1.17); LWK / non-African = 1.07 (1.06-1.09). Africa is a little longer, West Africa most. Differences are small (a few kb) but statistically clear (bootstrap by individual; this does not include caller or ARG-quality effects).
- Ghost tracts are not exponential (KS D 0.056-0.064 in every population), consistent with caller truncation or mixed ages.
- Neanderthal calibrator: in non-Africans Neanderthal-tract excess / ghost-tract excess = **2.49** (2.46-2.52). Simulated single pulses give 2.65 for a 120 ka pulse, 1.67 for 80 ka, 3.9 for 200 ka, so the non-African ghost tracts are consistent with a pulse **around 100-130 ka (pre-Out-of-Africa) in this crude calibration**; no caller model, so treat as rough.
- Within YRI: tracts at loci with no ghost outside Africa (n 20,734) vs tracts at loci shared with non-Africans (n 43,165): 29.8 vs 28.6 kb. For the strict YRI-only set (absent in LWK too, n 5,653) vs shared, ratio **1.06 (1.02-1.10)**: a small difference.
- Matched-locus: YRI vs non-African tracts at the same loci: 1.14 (1.12-1.15). Mixture fit (YRI = non-African shape + extra longer component) gives 9% weight, mean 72 kb, LRT 3,230, but the LRT is **not calibrated** for caller bias, so I do not rely on it.

### Simulated calibration (true tracts, msprime, 600 Mb each; Gravel 2011 OOA + checkpoint-3 demography; ghost pulses into YRI before the Out-of-Africa split)
| Scenario | YRI / non-African ratio (50 kb excess) | within-YRI ratio (YRI-only loci / shared loci) |
|---|---|---|
| single pulse 80 ka, 1% | 0.83 | |
| single pulse 120 ka, 1% | 0.82 (0.77-0.86) | 0.68 |
| single pulse 200 ka, 1% | 1.01 (0.94-1.10) | 0.87 |
| 120 ka + extra West-African pulse 43 ka, 0.5% | 1.28 (1.20-1.34) | 1.27 |
| 120 ka + West-African pulse 43 ka, 1% | 1.88 (1.79-1.97) | |
| 120 ka + West-African pulse 80 ka, 1% | 0.89 | |
Observed: **1.16 and 1.06**. Plot: step2_tract_lengths.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*.

**Plain verdict:** the observed West-African excess in tract length (1.16, within-YRI 1.06) sits **between** a single old pulse (0.7-1.0 in our simulations) and a clear extra recent pulse (1.3-1.9). It **cannot decide** between them: (i) the simulations have no caller model and TRACE's recall depends on tract length and on ARG quality, which differs between the African and non-African panels; (ii) the Out-of-Africa bottleneck and tract-length effects of population size change are only crudely modelled (simulated non-African tracts are longer than YRI under one old pulse, the opposite of what TRACE shows, which signals a caller/ARG difference or a model gap); (iii) LWK is also longer than non-Africans (1.07), which a West-Africa-only pulse would not explain by itself and fits a general "African vs non-African" difference. A small extra pulse (about 0.25-0.5%) at a recent date remains **possible but not demonstrated**; a single pre-Out-of-Africa pulse is not rejected. Untested hypothesis.

## Does this change stages B and C?
- **Stage B (shared-tract audit with matched controls):** keep it, and strengthen the control design. Step 2 shows YRI-only tracts are only about 6% longer than shared ones and tracts differ by population overall, so matched controls must match on tract length, local recombination/mappability and ARG quality, not only on position. Pull **length(cM) and t1s/t2s** for the matched sets in the same pass if the 0.5-1 GB subset can include them (these are in the TRACE tables; the local filtered copy dropped them). Run the LIT (1% / 0.6%) error and zero-error baselines side by side.
- **Stage C (2D CSFS YRI x CEU/CHB, Neanderthal masking):** keep it, and **raise its priority**. Step 0 shows the YRI-only CSFS cannot separate ghost from no-ghost once realistic error is allowed, so a caller-free test that uses a second population is now the main remaining discriminator. Simulate the 2D spectrum with the same error model (LIT and zero) before fitting, and include the small-fraction (0.25-1%) ghost grid from this stage. The Step 2 simulations also give ready-made ghost-in-all-humans vs ghost-in-YRI-only scenarios for the 2D comparison.
- Do not treat the checkpoint-3 "ghost favored" result as a baseline for B/C any more; the baseline is now "no clear winner under realistic error".

## Files and environment
followup/step0.py (REPS, TAG, MINREP env vars), step0_diag.py, results/step0_*, sim/ (models.json, new replicates, 8 MB), step2/ (observed.py, sim_tracts.py, sim_withinYRI.py, calibrate.py, results/), ../figures/ (curated in [CHARTS.md](../CHARTS.md)), scratch/venv (msprime 1.4.5, numpy, scipy, matplotlib, pandas; **kept for stage B**), scratch/ref/si.pdf and si.txt (D&S supplement text, 1.5 MB). No downloads except the two small supplement fetches; downloaded total unchanged for the 20 GB allowance.
