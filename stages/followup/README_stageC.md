# Stage C: joint (2D) spectrum, YRI x GBR and YRI x CHB, with Neanderthal masking (16 Dec 2026, ET)

**UNTESTED HYPOTHESIS work. Nothing here is a finding.** These are simplified simulations of published models fitted to a streamed 60-Mb random subset. This is not a reanalysis by D&S or TRACE.

## Question
Does a second population help separate (a) a ghost carried by all humans (entered before Out-of-Africa), (b) a West-Africa-only ghost, (c) no ghost, and (d) deep African structure? Neon's pitfall: Neanderthal ancestry in Europeans and East Asians can mimic a shared ghost, so it has to be masked.

## Verdict: leans "shared (all-human) signal", but every model misfits, so it is inconclusive on a second West-African group
- Across all 8 combinations (GBR or CHB; Neanderthal-masked or raw; no error or 1% / 0.6% error), the best model is the **all-human ghost** (pulse 120 ka, before Out-of-Africa; split 830 ka; 1%, the top of the grid tried).
- Neanderthal-masked, with 1% / 0.6% error. Log-likelihood vs best, 95% bootstrap CI over the 210 random pieces:

| Model | YRI x GBR | YRI x CHB |
|---|---|---|
| all-human ghost 1% | 0 (best) | 0 (best) |
| all-human 0.5% | -50 (-88 to -15) | -91 (-130 to -53) |
| both (West-Africa-only 0.25% + all-human 0.5%) | -55 (-91 to -23) | -100 (-139 to -63) |
| West-Africa-only, best (0.25%) | -114 (-188 to -49) | -162 (-236 to -94) |
| no ghost | -148 (-227 to -73) | -169 (-245 to -98) |
| deep structure (300 ka, m = 1e-4) | -340 (-477 to -221) | -421 (-547 to -296) |

  Without error the gaps are 2-4 times larger, with the same order.
- Adding a West-Africa-only component to the all-human ghost ("both") does **not** improve the fit.
- **The big caveat:** no model reproduces the non-African side. Even after masking TRACE Neanderthal / Denisovan tracts (3.0% of GBR and 2.7% of CHB individual-sites masked), the GBR / CHB high-frequency excess at Vindija-derived sites is **1.63 / 1.71**, while every simulated model gives 1.15-1.24. Masking lowered it from 1.95 / 1.90, so leftover, undetected Neanderthal ancestry (TRACE recall is incomplete) is a likely part of the gap. The residuals of the best model are concentrated in the corner of alleles that are **high-frequency in both YRI and GBR** (plot, right panel). The all-human ghost may win partly because it is the only model that pushes in that direction. That is exactly how Neanderthal leakage, a too-simple Out-of-Africa model, or higher ancestral-allele error could imitate a shared ghost.
- Observed YRI excess on this projection (20 chromosomes, random windows) is 1.25. With error, the West-Africa-only 0.25% model matches it best (1.26). The all-human 1% model overshoots (1.37) but fits the joint spectrum better.

**Plain reading:** the extra signal looks shared between Africans and non-Africans, not confined to West Africa. That fits the "one old ghost carried by everyone" idea (TRACE-like) better than a separate West-African group. But the models all miss the non-African spectrum badly, so this is a lean, not an answer. Together with stage B there is a puzzle: genome-wide, the signal looks shared, yet TRACE's own all-human tracts do not carry it. One untested way to reconcile them is that the shared ancestry sits mostly outside the tracts TRACE could call. Untested hypothesis.

## Method
- **Real data:** the same B+C stream (1000G phase 3 v5b hg19 + Vindija33.19). Only the 240 random 250-kb windows (60 Mb; 210 pieces with Vindija-derived sites) were used for the fit, to avoid the shared-tract regions. Sites are Vindija-derived (weights 1 / 0.5). YRI was hypergeometrically projected 216 -> 20 chromosomes.
- **Masking:** GBR and CHB individuals were masked at a site if TRACE labels either of their haplotypes NEA or DEN there (TRACE EUR = GBR, EAS = CHB; tracts lifted GRCh38 -> hg19 by endpoints; 103 / 83 of about 35-43 k tracts dropped). The remaining individuals were projected to 20 chromosomes (sites kept only with at least 20 unmasked chromosomes).
- **Simulations** (stageC/sim2d.py; msprime): 20 YRI, 20 CEU and 20 CHB diploids plus a Vindija-like genome, 40 replicates x 80 Mb per model, using the checkpoint-4 demography. True Neanderthal tracts in CEU / CHB were tagged through migration records and masked the same way (perfect recall, which is kinder than TRACE). The 1% / 0.6% error (stage A) was applied analytically to the 3D tables before projection.
- **Fit:** multinomial log-likelihood over the 21 x 21 spectrum, excluding the all-ancestral and all-derived corners, with a bootstrap over real pieces.
- **Note:** the all-region (B+C) set was not used for fits, and its masked GBR table has NaNs where fewer than 20 unmasked chromosomes remained (a known gap). The random-window results above are unaffected.

## Limits
- Simulated CEU stands in for real GBR.
- Only the all-human 0.5% and 1% fractions were tried, and the best is at the edge.
- There is one demographic background and one structure design.
- Simulated masking is perfect, while TRACE recall is incomplete.
- No chrX.
- 60 Mb is 2% of the genome.

## Files
stageC/: sim2d.py, run_rev.py (second worker on the same job list), stageC_real.py, plot_C.py. Results: results/stageC_results.json (fits and summary statistics) and results/real_2d.npz (observed 2D tables). Logs: sim2d.log, sim2d_rev.log, stageC_real.log. Plot: stageC_2d_csfs.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*. Data streamed: see README_stageB.md (B and C share one 4.008 GB stream).

## Sources
- Zhang Y, et al. 2026. TRACE. Science 393:eaef8874. doi:10.1126/science.aef8874; Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0). Neanderthal / Denisovan tract labels used for masking.
- Durvasula A, Sankararaman S. 2020. Sci. Adv. 6:eaax5097. doi:10.1126/sciadv.aax5097 (joint YRI-CEU CSFS idea, fig. S40; error values, SI S1.1).
- 1000 Genomes Project Consortium. 2015. Nature 526:68.
- Prüfer K, et al. 2017. Science 358:655.
- Gravel S, et al. 2011. PNAS 108:11983.
- Baumdicker F, et al. 2022. Genetics 220:iyab229.
- UCSC hg38ToHg19 chain.
