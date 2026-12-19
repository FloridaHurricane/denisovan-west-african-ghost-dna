# Stage D: is the shared-tract paradox new, and could TRACE's way of calling tracts cause it? (UNTESTED HYPOTHESIS)

Date: 16 Dec 2026 (ET). Everything here is exploratory and has not been peer reviewed. All results are labelled **untested hypothesis**.

Recap of the result being checked (stage B, README_stageB.md): on TRACE "all-human" ghost tracts (shared set S: 507 segments, 24.8 Mb, ghost-called in all six TRACE populations), the Durvasula & Sankararaman (D&S) 2020 Yoruba high-frequency excess is **lower** than in matched control regions. The difference is −0.21 (95% CI −0.37 to −0.04, p = 0.016). Every all-human-ghost model we simulated predicts it should be **higher** (+1.2 to +1.8).

## Part 1: has anyone already reported this? (literature check, about 30 min)

**Verdict: as far as we can find, nobody has published this exact test.** No paper or preprint we could find takes TRACE's shared ghost tracts and asks whether the D&S West African conditional-SFS signal is enriched inside them compared with matched controls. That said, the two sides are already linked in the literature:

1. **TRACE itself** (Zhang, Biddanda, Johnson, O'Dushlaine, Moorjani; Science 393, 2026, doi:10.1126/science.aef8874; preprint https://www.biorxiv.org/content/10.64898/2026.03.03.709416v1.full):
   - It explicitly contrasts its result with "models suggesting unique archaic introgression in West Africans" and calls its pre-OOA all-human event "most aligned with the model of Durvasula and Sankararaman".
   - It **also computed the SFS and conditional SFS for variants on its ghost segments** (supplement sections S4 and S5, figs S19–S21 and S28–S29). It reports that these are "consistent with a model of pre-OOA ghost introgression".
   - This is the closest prior work. We could not read the supplement: bioRxiv returned HTTP 429 three times to curl, and WebFetch timed out once. So we cannot say whether they compared against matched non-ghost regions. We suspect they did not, since the main text describes per-segment spectra, but that is not confirmed.
2. **Nature Genetics News & Views**, "Tracing 'ghost' ancestry in modern humans": https://www.nature.com/articles/s41588-026-02759-9. Only the first part could be read.
3. **Deep structure instead of a ghost:**
   - Ragsdale et al. 2023, Nature, "A weakly structured stem for human origins in Africa": https://www.nature.com/articles/s41586-023-06055-y.
   - Cousins, Scally & Durbin 2025, Nature Genetics (cobraa): https://www.nature.com/articles/s41588-025-02117-1.
   - Both explain African archaic-like signals without a distinct archaic ghost. They do not use TRACE segments.
4. **Other recent work, none of which runs this comparison:**
   - Pfennig et al. 2023 GBE review: https://academic.oup.com/gbe/article/15/4/evad054/7092825.
   - Ignoring structure can create spurious admixture (2024): https://doi.org/10.1038/s41559-024-02591-6.
   - "Two blind spots in the demographic inference of human origins" (arXiv 2026): https://arxiv.org/html/2608.27591v1.
   - "Human ancestors interbred with two distinct populations…" (bioRxiv 2026): https://www.biorxiv.org/content/10.64898/2026.03.22.713509v1.full.
   - Integer-partition super-archaic test (bioRxiv 2026): https://www.biorxiv.org/content/10.64898/2026.07.14.738421v1.full.
   - "Deciphering complete archaic introgression sequences" (bioRxiv 2026): https://www.biorxiv.org/content/10.64898/2026.07.23.740208v1.full.
5. **Citation lists searched:**
   - Semantic Scholar API: 6 papers citing TRACE and 144 citing D&S (OpenAlex counts 181 for D&S). Neither list showed a paper testing TRACE segments against the D&S statistic.
   - Europe PMC returned errors (500 twice, 503 once), and OpenAlex returned 429, so coverage is incomplete. Google Scholar was not queried directly.
6. **Gemini:** one call to gemini-4-neon (public science only). It suggested only Ragsdale 2023 and Cousins 2025, both already found and checked, and said it knew of no paper on (a) TRACE versus D&S or (b) ascertainment distorting the cSFS.

**Caveat:** TRACE was published recently (corrected 11 Sep 2026), so unpublished or in-review work could exist. "Looks unpublished" means only that we did not find it.

## Part 2: could TRACE's calling, on its own, make shared tracts look depleted? (simulation rule-out)

**Script:** stageD/sim_trace_proxy.py. It uses the same msprime demography as stages B and C (stageB/sim_masked.py: Gravel 2011 out-of-Africa plus an archaic background). Per model: 60 replicates × 16 × 5 Mb, with 50 YRI, 25 CEU and 25 CHB diploids plus Vindija.

**TRACE-like caller (assumptions):**
- It uses only modern samples' **true** genealogies (TRACE uses SINGER-inferred ones).
- For each haplotype, look at the branch that crosses t = 420 ka (TRACE: t = 15,000 generations at 28 years).
- Call the segment "archaic" when that branch is ≥ 25,000 generations long. TRACE's HMM uses this branch length plus a count of coalescent events; its gamma emissions are fitted by EM, which we did not reproduce.
- Merge calls and keep segments ≥ 50 kb (TRACE: >50 kb and 0.05 cM).
- Label a segment Neanderthal when ≥ 50% of it overlaps a true Neanderthal tract; otherwise it is "ghost". TRACE labels by sharing derived alleles with archaic genomes.
- Shared = 1-kb bins with ≥ 1 ghost-called haplotype in each of YRI, CEU and CHB.
- Controls = 10 equal-length runs matched on YRI diversity and Vindija-derived density (the stage B M2-style tier).

**Variants:**
- truth: the real ghost tracts.
- span: the base caller.
- span100kb: minimum length raised to 100 kb.
- span_rec70: each called segment kept with probability 0.7, mimicking TRACE's reported recall.
- span_lowt: t = 350 ka.
- An events-only caller (≥ 100 coalescent events) made essentially no calls and was dropped.

Errors are applied analytically: E0 means none; LIT means 1% polarity flips and 0.6% archaic-allele errors.

**Results (called shared minus matched controls, LIT; E0 is within ±0.07):**

| model | truth | span | span100kb | span_rec70 | span_lowt |
|---|---|---|---|---|---|
| all-human ghost, 80 ka | +1.36 | +0.93 (0.78 to 1.10) | +0.96 | +0.94 | +1.05 |
| all-human ghost, 120 ka | +1.16 | +0.84 (0.69 to 1.01) | +0.78 | +0.78 | +0.92 |
| both | +1.26 | +1.00 (0.79 to 1.21) | +0.90 | +0.95 | +1.12 |
| West-Africa-only | (no true shared) | −0.52 (−0.91 to −0.11) | none called | −0.61 | −0.11 |
| no ghost | n/a | −0.43 (−0.66 to −0.20) | none called | −0.45 | −0.49 |

**What this shows:**
1. **TRACE-style ascertainment alone does not produce the negative gap.** When the shared calls really are an all-human ghost, every caller variant keeps a clearly positive gap. Bootstrap P(gap ≤ −0.21) = 0 across 60 replicates. Calling shrinks the gap by about 0.3–0.4 but does not flip its sign. **The paradox survives this rule-out.**
2. **The falling excess at higher frequency thresholds is expected and does not tell the models apart.** In the all-human simulations, the excess inside called tracts also falls as the YRI called frequency rises: from 2.87 at "any" to 2.38 at ≥5% to 1.68 at ≥10%. The real trend is 1.18 → 0.99 → 0.72. In the ≥5% stratum the simulated gap shrinks to +0.03 to +0.44, but it stays well above the real value.
3. **What does produce a negative gap** is called "shared" tracts that are mostly **not** true all-human ghost. These are deep-coalescence or false-positive calls, under no-ghost or West-Africa-only histories (−0.4 to −0.6). Mixing the two, **about 75–80% of the called shared bp would have to be non-ghost calls** to reach −0.21 (stageD/results/stageD_mixture.json).
   - That is the main alternative to "the West African signal is a separate event". It would mean TRACE's shared ghost calls are dominated by something other than true introgression, such as deep structure, balancing selection, ARG errors or ILS.
   - It conflicts with TRACE's reported FDR (below 0.1–0.25% in simulations).
   - In our neutral simulations, false-positive shared calls cover only 0.02–0.07% of the genome, against 0.86% for the real S and 1.4–1.8% for the all-human proxy.
   - In the real data, S also has about 2.2× more Vindija-shared SNPs/Mb than the rest of the genome. False positives in the simulations are depleted in Vindija-derived sites (0.6–0.7×), while true ghost tracts are enriched (1.1×).

**Plain-language verdict (untested hypothesis):** A simple way of calling tracts like TRACE's does not explain the paradox. Two explanations remain:
- (a) the West African excess comes from a different source than TRACE's all-human ghost, which fits a West-Africa-specific or structured history; or
- (b) most of TRACE's real "shared" calls are not true archaic segments, for reasons our neutral simulations don't capture.

Telling (a) from (b) would need TRACE's per-segment posteriors and branch-time columns (we kept only mean_posterior locally) and, ideally, SINGER-inferred ARGs on simulations.

**Limits:**
- Our caller uses true genealogies, not SINGER ARGs. It does not refit TRACE's HMM, and it uses three populations, not six.
- The real strata thresholds apply across six populations; the simulated ones are YRI-only.
- Matching used only diversity and Vindija density, because recombination and mappability are uniform in the simulations.

## Files
- Plot: stageD_ascertainment_ruleout.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*
- Results: stageD/results/stageD_sim.json, stageD_mixture.json, analyze_out.txt
- Scripts: stageD/sim_trace_proxy.py, stageD_analyze.py, plot_D.py

## Downloads and cleanup
- New downloads this stage: about 0.005 GB (web and API text pages; bioRxiv 429 replies; one Gemini call). The venv was installed from the local pip cache. Project total is about 18.7 GB of the 20 GB cap. The TRACE tarball was not re-streamed. Logged in stageD/bytes_D.log.
- Deleted: stageD/scratch (venv, 300 simulation replicate files, Gemini request and response).
