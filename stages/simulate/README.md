# Checkpoint 3: do ghost-archaic models reproduce the West African (YRI) allele-frequency pattern? (16 Dec 2026, ET)

**UNTESTED HYPOTHESIS work. Nothing here is a finding.** These are simplified simulations of published models, not a reanalysis by the original authors. Debated points are labelled as debated.

## Verdict: GHOST FAVORED (qualified, within the models we tried)
In our simulations only models with a small, deeply diverged "ghost" population mixed into YRI can reproduce the real high-frequency excess (1.48 ± 0.06). The no-ghost baseline (1.02) and every deep-structure model we tried (best 1.10, maximum 1.15 over 26 structure models) cannot. This does **not** show that a ghost exists. It shows that, among the three families we tested, only the ghost family fits. See "What this does not show".

## Question
Checkpoint 2 reproduced the Durvasula & Sankararaman (D&S 2020) pattern: the YRI site frequency spectrum (CSFS) of alleles that are also derived in the Vindija Neanderthal has an excess at high frequency (a U-shape). The open question is whether that shape needs a ghost population, or whether a no-ghost or deep-structure model gives it too.

## Real target (from ../reproduce/)
YRI, 1000 Genomes phase 3, Vindija-derived alleles, projected to 50 people (100 chromosomes), 319 random 250 kb windows (79.75 Mb). Mean count in the 20–80% bins 8,666 ± 307 (D&S 8,800). High-frequency excess (mean of >80% bins ÷ mean of 20–80% bins) **1.48 ± 0.06**; flat would be 1.0.

## Method
- **Simulator:** msprime (Baumdicker et al. 2022, Genetics 220:iyab229; Kelleher et al. 2016), script sim.py. Mutation rate 1.25e-8, recombination 1e-8, 29 years per generation for archaic dates. Each replicate = 16 chunks × 5 Mb = 80 Mb, the same size as the real data. We simulate 50 YRI diploids (100 chromosomes) plus one Vindija-like Neanderthal sampled at 50 ka, and tabulate sites by (derived count in YRI, derived count in Vindija). The CSFS weights are the same as in the real data (1 for hom-derived, 0.5 for het).
- **Shared background in every model:** Gravel et al. 2011 (PNAS 108:11983) out-of-Africa model; modern human–Neanderthal split 550 ka; Neanderthal-to-non-African pulse 2.5%; early modern human into Neanderthal 2% at 100 ka (Kuhlwilm et al. 2016); data from 1000 Genomes phase 3 (Nature 526:68), archaic data Prüfer et al. 2017 (Vindija).
- **Families:**
  1. *base (no ghost):* the background only; ancestral size varied (7,310–25,000).
  2. *struct (deep structure, no ghost):* a second African lineage splitting from YRI at 300 or 550 ka with continuous migration m = 1e-4, 1e-3 or 1e-2.
  3. *ghost:* a ghost lineage splitting from the human/Neanderthal ancestor at 360, 550, 625 or 975 ka (the D&S 2020 range is 360 ka–1.02 Ma; TRACE's all-human ghost is about 830 ka, 95% CI 0.61–1.27 Ma), mixed into YRI as a single pulse 43 ka ago with fraction f (0.01–0.19 tested; D&S report 2–19%).
- **Screening then final:** 128 model variants (7 base, 26 struct, 95 ghost) at 20 replicates each. The 8 front-runners (best of each family plus close neighbours) then got **200 replicates each (1,600 runs)**. All fits below use these 200.
- **Fit metric (analyze.py):** (a) multinomial log-likelihood of the real per-bin counts under each model's pooled simulated spectrum, with a bootstrap over replicates for its uncertainty (plot_verdict.py); (b) a chi-square-like distance of the real spectrum from the model, where the noise comes from the replicate-to-replicate scatter and the real data's block jackknife (whichever is larger), with a replicate-based p-value (p_boot; the smallest possible with 200 replicates is 0.005); (c) the high-frequency excess with its replicate scatter. Ancestral-state error was set to 0.

## Results (200 replicates each)
| Family, best model | log-lik (95% bootstrap CI) | Δ log-lik vs ghost best | chi-square-like (99 bins) | p_boot | high-freq excess (real 1.48 ± 0.06) | z vs real |
|---|---|---|---|---|---|---|
| **Ghost** ghost_T625_f0.01_Na18500 (split 625 ka, f = 1%) | −139,241.6 (−139,251.8, −139,234.2) | 0 | 107.5 | 0.28 | **1.39** (rep. range 1.26–1.52) | 1.0 |
| **Deep structure** struct_T300_m0.0001_Na10000 | −139,602.4 (−139,618.0, −139,589.7) | −361 (−378, −345) | 281.7 | 0.005 (floor) | 1.10 (1.03–1.18) | 5.3 |
| **No ghost** base_Na18500 | −139,906.2 (−139,926.3, −139,887.0) | −665 (−686, −643) | 440.5 | 0.005 (floor) | 1.02 (0.94–1.10) | 6.5 |

Other ghost models: split 360 ka f = 1%: Δ −11, p_boot 0.24; split 360 ka f = 1.5%: Δ −22, excess 1.47; split 625 ka f = 1.5%: Δ −45, excess 1.56. **At D&S's posterior mean (f = 11%) the model overshoots badly** (excess 2.7, Δ −994) and f = 4.5% also fails (Δ −129, p_boot 0.005).
Sensitivity: dropping the lowest 9 frequency bins, ghost models still beat structure and no-ghost by hundreds of log-likelihood units (Δ −376 and −674) but the best ghost fit's p_boot falls to about 0.01 (ghost_T360_f0.015 best; ghost_T625_f0.01 is 4 units behind). So the ghost fit is the best of the three, not a perfect one.
Files: results/fit_final_e0_kmin1.csv and results/fit_final_e0_kmin10.csv (all columns), results/sim_props_final_*.json (model spectra), results/final_verdict_numbers.json (bootstrap numbers), results/final_verdict.png, csfs_models_vs_observed.png (adds the D&S-posterior f = 11% model).

## What this does not show
- **Limited model space.** We tried one structure design (two-lineage split plus constant migration). Other no-ghost explanations (selection, background selection, mis-oriented ancestral alleles, more complex structure or size changes) were not tried. A richer no-ghost model could close the gap.
- **The best ghost fraction is small.** The best-fitting ghost fractions (1–1.5%) are at the low end of our grid and well below D&S's 2–19%; D&S's own mean (11%) is rejected in this simplified setup. This is a tension with the original paper that we cannot resolve here (the cause could be our simplified single pulse, 43 ka date, sizes, or the Vindija conditioning). Debated point.
- **A ghost of about 1% is the same order of magnitude as TRACE's all-human ghost** (0.49–1.1%, about 0.83 Ma). Our model puts it only in YRI, so this test **cannot tell whether the signal is TRACE's shared ghost or a separate West-African-only group.** That is what checkpoint 4 is for.
- Misfit remains at the lowest-frequency bins (model low by up to 0.4 × mean at counts 2–3) and at 10–30% frequency (model low by about 0.2).
- The real data is a random 79.75 Mb subset (2.8% of the genome), with a block-jackknife error.
- chrX was not used (neither TRACE nor D&S has chrX).

## Sources
- Durvasula A, Sankararaman S. 2020. Sci. Adv. 6:eaax5097. doi:10.1126/sciadv.aax5097 (CC BY-NC 4.0).
- Zhang Y, Biddanda A, Johnson N, O'Dushlaine C, Moorjani P. 2026 (TRACE). Science 393:eaef8874. doi:10.1126/science.aef8874; data Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0).
- Baumdicker F, et al. 2022. Efficient ancestry and mutation simulation with msprime 1.0. Genetics 220:iyab229. Kelleher J, Etheridge AM, McVean G. 2016. PLoS Comput Biol 12:e1004842.
- 1000 Genomes Project Consortium. 2015. A global reference for human genetic variation. Nature 526:68–74.
- Gravel S, et al. 2011. PNAS 108:11983. Prüfer K, et al. 2017. Science 358:655 (Vindija). Kuhlwilm M, et al. 2016. Nature 530:429.

## Files
sim.py (simulator), models.json / mkmodels.py (model grid), run_batch.py (parallel runs), analyze.py (fits; usage: python analyze.py MIN_REPS ERR TAG TOPN, optional env KMIN), plot.py, plot_verdict.py, reps/ (raw per-replicate tables, 17 MB, kept so fits can be re-run), results/. The scratch Python environment was deleted; to re-run: python3 -m venv, then pip install msprime numpy scipy matplotlib (all free).

## Checkpoint 4 estimate: subtract TRACE's shared segments, then refit (free local Python only; UNTESTED HYPOTHESIS)
The TRACE tables are already local and filtered (../overlap/, 4.6 MB), so **no new TRACE download is needed.** Shared-by-all-populations tracts cover only **0.91%** of the callable autosome (24.8 Mb, 507 segments; 5.3 Mb at the 2% threshold). Subtracting them from the real 79.75 Mb data removes about 0.7 Mb, which will not change the spectrum measurably, so that version is cheap but uninformative. The informative version compares tracts, not just removes them:
| Option | What it does | Download (streamed) | Disk at once | Time (estimate) |
|---|---|---|---|---|
| A. Mask only | Re-stream the same 319 windows with the shared tracts masked, refit | about 2.1 GB | under 0.6 GB (0.4 GB of it venv) | 2–4 h |
| B. Shared tracts only | CSFS in the 24.8 Mb shared tracts vs the rest (about 26 MB per Mb of 1000G + Vindija) | about 0.65 GB | under 0.6 GB | 1–2 h |
| C. West-Africa-only tracts | CSFS in TRACE YRI-only tracts (absent outside YRI; 2% threshold, 56.5 Mb) vs the rest | about 1.5 GB | under 0.6 GB | 2–4 h |
| Re-simulations | Only if a masked refit is wanted for the ghost models: 8 models × 50 replicates | none | under 0.1 GB | about 0.5 h on 8 cores |
**Recommended: A + B + C together: about 4.3 GB of the 15 GB allowance, under 1 GB of disk at any time, about 5–8 h wall time, mostly download-limited (timing is an estimate; the speed of the earlier stream was not logged).** Power is the issue: 24.8 Mb holds only about 75 sites per middle bin, so B may come out too noisy to decide anything. If so the honest result is "inconclusive". This is also a spectrum-shape proxy, not a rerun of the D&S ArchIE segment calls (those are hg19 and were handled in ../subtract/). TRACE misses many segments (recall about 50% in its own preprint), so "not shared" partly means "not detected".
