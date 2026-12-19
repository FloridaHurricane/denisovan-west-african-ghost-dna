# Checkpoint 4 (16 Dec 2026, ET): is the West African ghost-like signal in TRACE's all-human ghost tracts, or somewhere else?
**UNTESTED HYPOTHESIS work. Nothing here is a finding. This is a spectrum-shape proxy on a streamed 175-Mb subset plus simplified simulations, not a rerun of the D&S ArchIE/ABC pipeline.**

## VERDICT (one line)
**No detectable difference (inconclusive):** the Yoruba high-frequency excess is spread over the genome and is NOT concentrated in TRACE's all-human ghost tracts (it is *lower* there, opposite to what all-human-ghost simulations predict), but TRACE Yoruba-only tracts look like the rest too, so a separate West-Africa-only group is neither supported nor excluded.

## Stage 2 method (all local, free Python; no Gemini)
1. **Data.** Same streamed pieces as stage 1 (1000G phase 3 v5b + Vindija33.19 snpAD mq25/mapab100, hg19) plus about 0.8 GB of new streaming: 570 extra pieces (about 18 Mb) of D&S YRI windows with archaic frequency 5-10% that were not yet covered. Total streamed in the whole checkpoint: **7.65 GB** (bytes.log; stage 1 = 6.82 GB, stage 2 = about 0.83 GB including about 0.04 GB of a restarted batch). Limit 15 GB.
2. **Sets** (stage 1 plus variants; build_sets.py, build_variants.py). TRACE tables are GRCh38 and were lifted to hg19 one 1-kb bin at a time with the UCSC hg38ToHg19 chain (pyliftover; at most 25 of 56,472 bins dropped per set); D&S is native hg19.
   S = TRACE shared by all 6 populations (any haplotype: 24.8 Mb; also at >=2%, >=5%, >=10% of haplotypes); W = D&S YRI windows (P>=0.9999, mask>=0.7) with archaic frequency >=10% (44.4 Mb, minus S); T = TRACE Yoruba-only (absent outside YRI incl. LWK) >=2% (55.1 Mb, minus S and W; also >=5%, >=10%); R = random rest (45.8 Mb streamed). D&S bands: 5-10%, 10-20%, >=20%.
3. **Statistic.** Same as checkpoints 2-4: YRI CSFS of alleles derived in Vindija (weight 1 hom / 0.5 het), hypergeometric projection to 100 chromosomes, high-frequency excess = mean of >80% bins / mean of 20-80% bins (flat = 1). 95% CIs and p-values: **2,000 paired block bootstraps** over the 3,523 streamed pieces (the same resample for every set, so differences are paired). Shape test: Wald chi-square (df 4) on log class ratios (bins 1-4, 5-19, 81-94, 95-99 versus 20-80%) with the bootstrap covariance.
4. **Refit ("mask each set and refit").** The 8 checkpoint-3 front-runner models (msprime; ghost, deep-structure, no-ghost; their pooled 200-replicate spectra, ../simulate/results/sim_props_final_e0_kmin1.json) were scored by multinomial log-likelihood on each set's observed spectrum and on masked combinations (all streamed; minus S; minus S and W; minus S and T; rest only), with bootstrap CIs for ghost-minus-structure and ghost-minus-no-ghost.
5. **Re-simulation with shared tracts masked** (sim_masked.py, run_simmasked.py). msprime 1.4.5 / tskit 1.0.4, same Gravel et al. 2011 demography as checkpoint 3 plus 10 CEU + 10 CHB diploid samples. Ghost lineages are tagged through the migration table, so for every simulated tract we know which sampled haplotypes carry ghost ancestry. "Shared" tracts are defined like TRACE's: ghost ancestry in at least one haplotype of YRI, CEU and CHB ("any"), or in >=5% of YRI and >=10% of CEU and CHB haplotypes ("freq"). The Yoruba CSFS is then tabulated inside and outside those tracts. Models (about 110 replicates of 80 Mb each, stopped early from a planned 200 because the intervals were already narrow): Y = West-Africa-only ghost (43 ka pulse, 625 ka split, 1%; the checkpoint-3 best); A = all-human ghost (pulse before the out-of-Africa split, 80 ka (120 ka in one variant); split 830 ka as in TRACE or 625 ka; 0.5%, 1%, 2%); B = both; N = no ghost.

## Stage 2 results
**Per-set high-frequency excess in Yoruba** (95% CI; sites = Vindija-derived informative SNPs per middle bin):
| set | Mb | sites/bin | excess | 95% CI | minus rest | p (bootstrap) |
|---|---|---|---|---|---|---|
| R rest of genome | 45.8 | 154 | 1.53 | 1.40-1.69 | - | - |
| S TRACE shared (any hap) | 24.8 | 199 | 1.18 | 1.04-1.35 | **-0.35** (-0.57 to -0.13) | 0.003 |
| S shared >=2% / >=5% / >=10% | 5.3 / 1.6 / 0.6 | 60 / 30 / 17 | 1.24 / 0.99 / 0.72 | wide (0.90-1.69 / 0.60-1.70 / 0.33-2.00) | -0.29 / -0.54 / - | 0.25 / 0.12 / - |
| T TRACE Yoruba-only >=2% | 55.1 | 217 | 1.51 | 1.40-1.65 | -0.02 (-0.21 to +0.16) | 0.84 |
| T >=5% / >=10% | 10.8 / 1.4 | 44 / 6 | 1.74 / 0.97 | 1.42-2.12 / 0.58-1.60 | +0.21 / -0.56 | 0.27 / 0.08 |
| W D&S West-African >=10% | 44.4 | 228 | 1.49 | 1.32-1.68 | -0.04 (-0.28 to +0.19) | 0.70 |
| D&S >=20% / 10-20% / 5-10% bands | 13.9 / 30.5 / 21.4 | 96 / 132 / 81 | 0.84 / 1.96 / 2.11 | 0.70-1.01 / 1.69-2.27 / 1.84-2.44 | -0.69 / +0.42 / +0.58 | 0.0005 / 0.006 / 0.0005 |
Other cut-offs (>70% vs 20-70%, >90%, 30-70% middle) keep the same ordering (stage2_sensitivity_table.csv). Same pattern in MSL/ESN/GWD at stage 1.
- **Shape tests (Wald, df 4):** S vs R p = 0.043; T vs R p = 0.27; T vs S p = 0.042; W vs R p = 1e-34.
- **The D&S windows are circular.** They are chosen by archaic-segment frequency in the very same Yoruba genotypes, which creates a bump at 5-19 derived copies and makes the excess fall with higher window frequency (slope -7.5 per unit frequency, 95% CI -9.4 to -5.7). W's overall 1.49 matching the rest is therefore partly a coincidence of the bands averaging out; W is not used for the verdict.
- **Refit of the checkpoint-3 models** (gain of best ghost model per 1,000 weighted sites; total in brackets with 95% bootstrap CI; versus best deep-structure / versus no-ghost): rest R +13.7 / +23.8 (+270 [148, 425] / +469 [304, 671]); TRACE Yoruba-only +10.9 / +20.2 (+293 [183, 448] / +546 [393, 745]); D&S W +3.3 / +7.8 (+98 [-46, 260] / +228 [37, 436]); **TRACE shared S -2.4 / +2.1 (-52 [-193, 148] / +45 [-162, 322]; not distinguishable)**; all streamed +5.3 / +12.3 (+519 / +1,198); **all streamed with S masked +7.5 / +15.2 (+571 / +1,153).** So masking the shared tracts changes nothing for the model comparison (they hold under 1% of the genome), and ghost-type models still beat deep-structure and no-ghost models in every set big enough to tell (R, T, all). Best ghost model: split 625 ka, f = 4.5% (all streamed, T, W) or split 360 ka, f = 1.5% (rest). Debated point inherited from checkpoint 3: fitted ghost fractions are 1-4.5%, below D&S's 2-19%.
- **Simulation predictions for the shared tracts** (about 110 replicates; contrast = excess inside shared tracts minus outside):
| model | ghost ancestry in YRI | shared tracts masked (any / freq) | overall excess | inside-outside (any) | inside-outside (freq) |
|---|---|---|---|---|---|
| Y West-Africa-only 625 ka 1% | 0.9% | 0.10% / 0.02% | 1.40 | (almost no shared tracts) | (almost none) |
| A all-human 830 ka 0.5% | 0.5% | 1.09% / 0.46% | 1.22 | +1.84 (1.72-1.97) | +1.53 (1.34-1.74) |
| A all-human 830 ka 1% | 1.0% | 2.21% / 0.95% | 1.39 | +1.55 (1.44-1.66) | +1.24 (1.08-1.40) |
| A all-human 830 ka 2% | 2.0% | 4.83% / 2.31% | 1.71 | +1.34 (1.26-1.42) | +1.06 (0.97-1.15) |
| A all-human 625 ka 1% | 1.0% | 2.34% / 1.04% | 1.27 | +1.15 (1.07-1.23) | +0.89 (0.80-1.00) |
| A all-human 830 ka 1%, pulse 120 ka | 1.0% | 2.55% / 1.45% | 1.26 | +1.12 (1.05-1.19) | +0.80 (0.72-0.89) |
| B both (0.5% + 0.5%) | 0.45% + 0.50% | 1.33% / 0.54% | 1.42 | +1.68 (1.54-1.81) | +1.33 (1.16-1.52) |
| **Observed (real data)** | TRACE 0.49-1.1% | 0.91% (S, any) | 1.43-1.48 | **-0.35 (-0.57 to -0.13)** | - |
 The all-human-ghost models reproduce the overall excess (A 830 ka 1%: 1.39 vs 1.43-1.48 observed; whole-spectrum log-likelihood within 0.4 of the best simulated model, and better than the West-Africa-only model by 457), so the **overall spectrum alone cannot separate the two ideas** (as found in checkpoint 3). The tract-level contrast can: every all-human model predicts a clearly higher excess inside shared tracts (+0.8 to +1.8; even a 10% admixture of true shared tracts into S predicts +0.1 to +0.18, a 50% admixture +0.5 to +0.8), whereas the real shared tracts show -0.35. The real S spectrum is also fitted far worse by the simulated inside-shared spectra than by the outside spectra (log-likelihood about -99,200 to -101,100 inside versus about -98,250 to -98,470 outside, 21,634 sites).

## How to read this (untested hypothesis, mainstream framing)
- **Signal matches the shared ghost? No.** The excess is not found where TRACE says all humans carry ghost DNA, and the simulations say it should be there if that ghost were the source.
- **Separate West-Africa-only group supported? No evidence either way.** TRACE Yoruba-only tracts (55 Mb; 2%) have the same excess as the rest (diff -0.02, CI -0.21 to +0.16), and the D&S windows cannot be used as a clean test (circular selection).
- **Why shared tracts might be lower (further untested hypotheses, not tested here):** they hold about twice as many Vindija-shared SNPs per Mb (923 vs 426), so they may be unusually deep-coalescence or balancing-selection regions (different spectrum for non-ghost reasons), or TRACE's "shared" calls may include artefacts. TRACE recall is incomplete (about 50% in its preprint), so "not shared" partly means "not detected", and the unmasked rest still contains undetected ghost.
- **Power limits.** The sets have about 150-230 informative sites per middle bin, giving CIs of about +-0.15 on the excess; the 5.3 Mb (>=2%) and smaller shared sets are too noisy; chrX is not in TRACE or D&S; the real data is a 175-Mb subset (6% of the genome); the simulations are simplified (single pulse, one demographic model, ancestral-state error 0, TRACE detection simulated by tagging only).
- **Next steps if wanted:** a hotspot of the 507 TRACE shared segments (largest on chr8, chr16, chr6) to test the "deep-coalescence region" idea against recombination rate and diversity; a richer no-ghost model (selection, size changes) for the circular D&S windows.

## Stage 2 files
stage2_real.py, stage2_sim.py, stage2_plot.py, sim_masked.py, run_simmasked.py, build_variants.py, make_jobs_band.py, patch*.py (small edits); results: **stage2_final_plot.png**, stage2_real_summary.json, stage2_sensitivity_table.csv, stage2_sim_summary.json, stage2_real_spectra.npz, variants_hg19.json, band_5_10_extra.json, bytes.log, bytes_stage1.log, fetch*.log, simmasked.log. Deleted at the end: scratch/ (per-piece arrays, indices, chain files), simreps/ (raw simulation tables, rebuildable with run_simmasked.py), venv/ (pip: msprime, pyliftover, matplotlib). To rerun, recreate a venv with those packages and the chain/panel files (all free downloads).

## Sources and licences
- Zhang Y, Biddanda A, Johnson N, O'Dushlaine C, Moorjani P. 2026 (TRACE). Science 393:eaef8874, doi:10.1126/science.aef8874; data Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0).
- Durvasula A, Sankararaman S. 2020. Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097 (CC BY-NC 4.0); ArchIE maps from the authors' release, github.com/sriramlab/afr_archaic_maps.
- 1000 Genomes Project Consortium. 2015. A global reference for human genetic variation. Nature 526:68-74 (phase 3 v5b; IGSR open data).
- Prüfer K, et al. 2017. Science 358:655 (Vindija33.19 snpAD calls, MPI-EVA).
- msprime: Baumdicker F, et al. 2022, Genetics 220:iyab229; Kelleher J, Etheridge AM, McVean G. 2016, PLoS Comput Biol 12:e1004842. tskit 1.0.4. Demography: Gravel S, et al. 2011, PNAS 108:11983; Kuhlwilm M, et al. 2016, Nature 530:429.
- UCSC liftOver chain files hg38ToHg19 and hg19ToHg38 (Kent WJ, et al. 2002, Genome Res 12:996; hgdownload.soe.ucsc.edu, free for research use); pyliftover.
- Block bootstrap / Wald approach: standard methods (Efron & Tibshirani 1993).

---
# Stage 1 record (kept unchanged)
## Checkpoint 4, STAGE 1 (16 Dec 2026, ET): Vindija-conditioned Yoruba CSFS inside TRACE-shared, D&S West-African and TRACE Yoruba-only tracts
**UNTESTED HYPOTHESIS work. Nothing here is a finding.** Stage 2 (comparison, refit, verdict) NOT started.

## Sets (all converted to hg19, the build of 1000G phase 3, Vindija snpAD calls and the D&S release)
- TRACE tables are GRCh38 1-kb bins; each bin lifted hg38->hg19 with UCSC hg38ToHg19.over.chain.gz (pyliftover); bins with unmapped ends, chromosome change or >50 bp length change dropped (<=25 of 56,472 bins per set), then merged. D&S calls are natively hg19 (no lift). Script: build_sets.py.
- S = TRACE shared by all 6 populations, any haplotype: 514 segments, 24.81 Mb (hg38 24.82 Mb). S2 = same at >=2% in all populations: 5.32 Mb (sensitivity; subset of S).
- W = D&S YRI strict windows (P(archaic)>=0.9999, mask>=0.7) with frequency >=10% among 100 YRI haplotypes (894 windows, 44.7 Mb), minus S -> 44.36 Mb (S removes 0.34 Mb of it).
- T = TRACE Yoruba-only ghost (>=2% of YRI haplotypes, absent outside YRI incl. LWK, 56.5 Mb) minus S and W -> 55.08 Mb. (Overlap D&S>=10% with TRACE Yoruba-only: 1.37 Mb of 44.7 Mb; with S: 0.34 Mb; S and T do not overlap by construction.)
- R = rest: 200 of the 600 random 250-kb windows of checkpoint 2 (seed 20261216, then sample seed 4), minus S, W, T: 47.76 Mb.
- Sets are mutually exclusive (W, T and R have S/W/T removed). Files: sets_hg19.json, sets_summary.json, sets_stats_raw.json.

## Streaming
Reused the checkpoint-2 code (fetch_regions.py helpers) in fetch4.py: tabix byte ranges from 1000G phase 3 v5b (EBI) and Vindija33.19 snpAD mq25/mapab100 (MPI-EVA). 2,941 pieces over a 174.5 Mb span; 8 pieces had no 1000G data (gaps). Two fixes during the run: (1) tabix linear index repeats offsets in empty windows, which made the first range estimate too short (checked: re-fetched 6 test pieces gave identical SNPs and counts); (2) the first extension loop cap tripped once ("too many extensions") on a Vindija region; I replaced it with a doubling step and a higher cap, then resumed (existing pieces skipped). The run was also interrupted once by the agent session (not a code error). Total streamed: 6.82 GB (bytes.log), well within 15 GB; disk now 51 MB for this folder (31 GB free on /workspace).

## Stage 1 results (YRI, projected to 100 chromosomes, Vindija-derived weights 1 / 0.5; 95% CI by 1,000 block bootstraps over streamed pieces)
| set | Mb | Vindija-called SNPs | YRI high-freq excess (>80% / 20-80%) | 95% CI | low-freq excess | mid-bin sites (unweighted, per bin) |
|---|---|---|---|---|---|---|
| S TRACE shared (any hap) | 24.8 | 691,887 | **1.18** | 1.04-1.36 | 1.75 | 199 |
| S2 shared >=2% | 5.3 | 187,335 | 1.24 | 0.91-1.68 | 1.72 | 60 |
| W D&S West-African >=10% (minus S) | 44.4 | 815,919 | **1.49** | 1.32-1.66 | 2.25 | 228 |
| T TRACE Yoruba-only >=2% | 55.1 | 1,098,490 | **1.51** | 1.40-1.64 | 1.97 | 217 |
| R random rest | 47.8 | 813,938 | **1.53** | 1.39-1.69 | 2.22 | 154 |
Differences (bootstrap): S - R = -0.35 (CI -0.56 to -0.13; 99.7% of replicates <=0); W - R = -0.04 (-0.27 to +0.16); T - R = -0.02 (-0.21 to +0.15); W - S = +0.30 (+0.07 to +0.53). Other populations show the same ordering (e.g. MSL 1.14 / 1.43 / 1.51 / 1.50).
Reading (first look only): the excess is NOT concentrated in the D&S West-African windows or in TRACE Yoruba-only tracts (both equal the rest of the genome within error); it is LOWER in the all-human shared tracts. Caveats: S is small and its Vindija-sharing density is ~2x higher (923 vs 426 SNPs/Mb), so it is a different kind of region; "rest" still contains undetected ghost segments (TRACE recall about 50%, ArchIE misses); this is a spectrum-shape proxy, not an ArchIE or demographic refit; the mid-bin counts have only a few hundred sites, so CIs of +-0.15 to +-0.17 are the power limit for 45-55 Mb sets (S2 at 5 Mb is too noisy).

## Files
build_sets.py, build_sets_lib.py, make_jobs.py, fetch4.py, csfs4.py; stage1_summary.json (all pops), stage1_csfs_YRI_proj100.csv (per-bin counts, proportions, bootstrap bands), stage1_csfs_by_set.png, bytes.log, fetch.log; scratch/reg (38 MB per-piece arrays, kept for stage 2), scratch/ chain files and venv (about 12 MB).
Sources: TRACE Zhang et al. 2026 Science 393:eaef8874, Zenodo 10.5281/zenodo.19685110 (CC-BY-4.0); Durvasula & Sankararaman 2020 Sci Adv 6:eaax5097 (authors' ArchIE release); 1000 Genomes Consortium 2015 Nature 526:68; Prüfer et al. 2017 Science 358:655 (Vindija); UCSC liftOver chains.
