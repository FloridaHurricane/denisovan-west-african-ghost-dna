# Stage F: head-to-head model fit of the negative shared-tract gap (UNTESTED HYPOTHESIS)

Date: 16 Dec 2026 (ET). Everything below is simulation on the box. All of it is an untested hypothesis, not a finding about real people or populations.

## Question
The real-data gap (stage E; excess of high-frequency Vindija-derived alleles in YRI inside TRACE "all-human" ghost tracts minus matched controls) is **-0.24 (95% CI -0.40 to -0.05)**, **-0.37** (-0.62 to -0.04) in the high-posterior third, **-0.51** (-0.74 to -0.14) at post_minpop >= 0.95, and **-0.39** (-0.71 to -0.01) in the old-proxy third (stage E2). Which simulated model can produce a negative gap through the same caller and the same statistic?

## Models (msprime 1.4.5 + demes 0.2.3, 29 y/gen, mu 1.25e-8, rho 1e-8)
- **A1 / A2 Ragsdale 2023, no ghost.** Weakly structured stem, YAMLs from Ragsdale et al. 2023, Nature 617:755, doi:10.1038/s41586-023-06055-y, Supplementary Data MOESM4 (md5 47c8b8334cef56b7d9ee022d59b57d78). I used validation_models/YRI_CEU/merger_with_stem_migration.yaml (A1) and .../continuous_migration.yaml (A2), the fits that use YRI and CEU. I added, not part of the published model: a CHB deme splitting from CEU at 23 ka (Gravel 2011 size 1,000 to 13,100) so the "shared in YRI, CEU, CHB" definition could be applied, and a Vindija sample at 50 ka from the model's Vindija lineage. Neanderthal introgression into CEU is the model's own 1.5% pulse at 45 ka (NI deme). The "stem2 into YRI" 18.8% pulse is the model's own and is not a ghost I added.
- **N_base** Gravel 2011 OOA plus Neanderthal pulse (stage B/D demography), no ghost.
- **B1** West-Africa-only ghost pulse (625 ka split, 1%, stage B Y_T625_f0.01). **B2** same at 11% (D&S 2020-like size).
- **C** all-human ghost, 1% (A_T830_f0.01). **D1** both, 0.5% + 0.5%. **D2** both, 11% West-African + 1% all-human.
- Caller = stage D TRACE-like proxy on the true modern-only genealogy (branch crossing 420 ka, span >= 25,000 gen, segments >= 50 kb, NEA-labelled if >= 50% overlap with true Neanderthal tract, shared = >= 1 call in each of YRI, CEU, CHB). Statistic and matched controls (K = 10, matched on YRI-polymorphic and Vindija-derived density) as stages B/D/E. Error model LIT (1% polarity flip, 0.6% archaic error); E0 is in the JSON.
- Replicates: 80 Mb each (16 x 5 Mb; YRI 50, CEU 25, CHB 25 diploids). A1, A2, B1, B2, N_base: 200 reps (16 Gb). C, D1, D2: 60 reps (4.8 Gb) since they make hundreds of units. CIs = bootstrap over replicates, 2,000 draws.
- Strata: "old" = tertiles of the mean upper end time of the called branches (t2); "conf" = tertiles of called branch length (span, a stand-in for the caller's confidence). These are simulation analogues of the stage E2 and stage E strata, not the same quantities.

## Results (LIT errors; gap = excess in called shared units minus matched controls)
| model | reps | shared units | reps with zero units | % genome called shared | gap all (95% CI) | old third | young third | long-branch third |
|---|---|---|---|---|---|---|---|---|
| A1 Ragsdale merger, no ghost | 200 | 19 | 91% | 0.006% | **-0.42 (-1.05, +0.25)** | -1.16 (-2.26, -0.12) | -0.65 (-1.16, -0.19) | -0.82 (-2.11, +0.22) |
| A2 Ragsdale cont. migration | 200 | 20 | 91% | 0.007% | **-0.41 (-0.91, +0.30)** | +0.09 (-1.15, +2.71) | -0.97 (-1.51, -0.36) | -0.20 (-0.96, +1.37) |
| N_base no ghost | 200 | 208 | 36% | 0.074% | **-0.40 (-0.52, -0.27)** | -0.55 (-0.74, -0.36) | -0.23 (-0.48, +0.06) | -0.51 (-0.72, -0.30) |
| B1 W-Afr ghost 1% | 200 | 169 | 45% | 0.061% | **-0.59 (-0.79, -0.36)** | -0.85 (-1.17, -0.46) | +0.04 (-0.45, +0.64) | -0.74 (-1.09, -0.31) |
| B2 W-Afr ghost 11% | 200 | 24 | 89% | 0.009% | +0.24 (-1.17, +3.32) | +0.32 (-1.74, +9.26) | -1.55 (-2.27, +0.39) | +0.32 (-1.74, +9.26) |
| C all-human ghost 1% | 60 | 910 | 0% | 1.71% | **+1.15 (+1.00, +1.30)** | +1.89 (+1.57, +2.20) | +0.43 (+0.24, +0.66) | +2.05 (+1.71, +2.38) |
| D1 both 0.5% + 0.5% | 60 | 518 | 0% | 0.97% | **+1.06 (+0.86, +1.29)** | +1.27 (+0.87, +1.75) | +0.48 (+0.16, +0.81) | +1.46 (+1.05, +1.93) |
| D2 both 11% + 1% | 60 | 889 | 0% | 1.63% | **+0.39 (+0.22, +0.58)** | +1.34 (+0.97, +1.71) | -0.30 (-0.52, -0.05) | +1.23 (+0.84, +1.64) |
| *observed (stage E/E2)* | | 514 | | 0.86% (6 populations) | *-0.24 (-0.40, -0.05)* | *-0.39 (-0.71, -0.01)* | *-0.09 (-0.32, +0.20)* | *-0.37 (-0.62, -0.04)* |

Full numbers (E0 and LIT, excess in/control, bootstrap p, units per 80 Mb): results/stageF_modelfit.json. Plot: stageF_model_fit.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*.

## Zero-unit replicates: what it means
A replicate with zero units means the caller produced no 1-kb stretch with a Ghost call in all three of YRI, CEU and CHB anywhere in 80 Mb. There is then nothing to compare, so that replicate contributes no gap. I did not drop such reps from the bootstrap (empty reps are resampled like any other), and I did not call it a gap of 0. The gap for these models is therefore conditional on a shared set existing, and rests on only 19, 20 and 24 units for A1, A2, B2 (169-208 for B1, N_base). Their CIs are wide and for A1/A2/B2 include zero. The rate of empty reps is itself a result: the no-ghost models and the 11%-West-African model make almost no "shared" sequence.

## Reading it
1. Every model that makes a shared set about as big as the real one (C 1.7%, D1 1.0%, D2 1.6% of genome vs 0.86% observed) has a **positive** gap, +0.39 to +1.15, CIs excluding zero and the observed value. D2 is the closest (+0.39) and is negative only in its young third (-0.30), the opposite of the observed old-third pattern.
2. Every model with a negative gap (A1, A2, N_base, B1) makes a shared set 12 to 130 times smaller than observed (0.006% to 0.07% vs 0.86%). Those few units are false calls (for B1 the true ghost tracts alone have gap +1.2, so the called units are not the real ghost). Their negative gap is the same effect as stage D's N_base (-0.43) and the old/long-branch strata are the most negative, matching the direction seen in real data.
3. Ragsdale 2023 structure with no ghost can give a negative gap (-0.4, CI crossing zero for the all-units test), the same as the simple no-ghost model, but it cannot supply the amount of shared sequence TRACE reports under this caller proxy. B2 (the D&S-like 11% pulse alone) also makes almost no all-human shared sequence, as expected since a West-Africa-only pulse is not in CEU/CHB.
4. No tested model reproduces both the size (about 0.9%) and the negative sign of the shared set. Stage D's mixture result (about 55% to 80% of called shared sequence would have to be false calls) still stands as the one route to both.

## Verdict (untested hypothesis, plain language)
**Can't tell between two separate sources and the 2023 no-ghost structure, and the simple versions of each fail on their own.** A real all-human ghost (C, D1, D2) gets the amount right but the gap positive. Structure with no ghost (A1, A2, N_base) can give a negative gap but makes about 1% to 9% of the shared sequence actually seen. The real result looks like a mix of the two (a shared set that is largely real ghost plus a large share of false or structure-driven calls) or a model we did not test. The old-third pattern (more negative in old spots) appears in the no-ghost models too (A1, N_base, B1), so it does not point to a separate source.

## Caveats
- Caller is a proxy built on the true simulated genealogy, not TRACE itself; threshold chosen on Gravel-type models (stage D) and not re-tuned for the Ragsdale models. Real TRACE uses inferred ARGs, so false-call behaviour on deep structure may differ.
- Shared set uses 3 simulated populations (real: 6). Shared sizes are not strictly comparable.
- Ragsdale models were fit to MSL/GBR-like or YRI/CEU data without archaic ghosts; I grafted CHB. Neanderthal pulse into CHB comes via CEU in their tree (shared ancestry), approximating Gravel's.
- Few units in A1, A2, B2: wide CIs. Models C/D1/D2 have 60 reps only; D variants with other ghost sizes (e.g. 20% W-Afr + 0.5% all-human, 11% + 0.25%) were defined but not run; those would be the next test of whether a two-source model can turn the sign negative while keeping the shared size.
- Strata are simulation analogues of the real strata, defined by simulated branch times and lengths, and the young/old differences were not tested formally.

## Files
- sim_modelfit.py (simulation; reuses stageB/sim_masked.py and stageD/sim_trace_proxy.py), analyze_modelfit.py, plot_F.py
- results/stageF_modelfit.json
- ragsdale2023_demes/demes_models/ (published YAMLs, 33 KB zip contents)
- stageF_model_fit.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*
- Scratch (venv, raw reps) deleted after saving results; rerun with a venv of msprime 1.4.5, demes 0.2.3, numpy, scipy.

## Sources
- Ragsdale AP, Weaver TD, Atkinson EG, et al. A weakly structured stem for human origins in Africa. Nature 617, 755-763 (2023). https://doi.org/10.1038/s41586-023-06055-y . Supplementary Data (Demes YAMLs): https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06055-y/MediaObjects/41586_2023_6055_MOESM4_ESM.zip
- Gower G et al. 2022 Demes; Baumdicker F et al. 2022 msprime 1.0 (Genetics 220:iyab229).
- Gravel S et al. 2011 PNAS 108:11983; Durvasula & Sankararaman 2020 Sci Adv 6:eaax5097; Zhang et al. 2026 TRACE (Science 393, doi:10.1126/science.aef8874).
- Stage A-E READMEs in followup/.
- Zenodo 10.5281/zenodo.19685110 retried once at 19:14 ET: HTTP 403, accepted, no workaround.

## Budget
Download in stage F: 33 KB. Project total about 27.1 GB of the 30 GB cap. Paid calls in stage F: 0 (2 gemini-4-neon calls in the whole project). Compute: 1,180 simulated replicates (80 Mb each) on the box, free local Python.


---
# Stage F2 addendum (16 Dec 2026, ~21:05 ET): two-source variants and a ghost + false-call mixture (UNTESTED HYPOTHESIS)

Same simulator, caller proxy, statistic and LIT errors; 60 replicates (4.8 Gb) each. C and N_base were re-simulated with the same seeds and reproduced stage F exactly (C +1.15, N_base -0.37), a check on reproducibility.

| model | % genome shared | reps with zero units | gap all (95% CI) | old third | young third | long-branch third |
|---|---|---|---|---|---|---|
| D3: 20% West-African + 0.5% all-human | 0.85% | 0% | **+0.27 (+0.09, +0.45)** | +0.62 (+0.30, +0.96) | -0.16 (-0.41, +0.12) | +0.54 (+0.23, +0.90) |
| D4: 11% West-African + 0.25% all-human | 0.48% | 5% | **+0.35 (+0.09, +0.65)** | +0.54 (0.00, +1.17) | -0.20 (-0.64, +0.29) | +0.68 (+0.09, +1.44) |
| C2: all-human 0.5% (mixture ingredient) | 1.13% | 0% | +1.15 (+0.95, +1.34) | +1.57 | +0.51 | +1.70 |
| observed | 0.86% | | -0.24 (-0.40, -0.05) | -0.39 | -0.09 | -0.37 |

D3 matches the observed shared fraction almost exactly but its gap is positive, and its strata run the wrong way (young negative, old positive). Bigger West-African pulses pull the gap down (D1 +1.06 → D2 +0.39 → D3 +0.27) but none of the two-source settings reached zero.

**Mixture** (results/stageF2_mixture.json): genuine all-human-ghost shared units (C or C2) mixed with N_base-type false/structure-driven shared units at a fixed total of 0.9% of the genome, false share pi, bootstrap over replicates of each source (1,000 draws). The gap falls from +1.15 (pi = 0) through 0 at pi ≈ 0.6–0.65 to -0.37 (pi = 1). The gap's CI first falls fully below zero at **pi ≥ 0.85–0.9**; the observed -0.24 is consistent with **pi 0.7–1.0**. That needs false shared calls at 8 to 12 times the rate this caller proxy makes under a no-ghost model, i.e. most of TRACE's shared set being something other than a shared ghost.

**F2 verdict (untested hypothesis):** No two-source model produced a negative gap with a realistic shared fraction. Only the mixture gets both, and only if roughly 70–100% of the shared set is false or structure-driven calls. Together with stage G (the depletion is strongest in San and Mbuti), this points away from two separate ghost sources and toward the shared tracts' own properties (structure, ILS, or ascertainment/covariates; stage H tests the last).

Files: analyze_modelfit.py (OUTJSON env), mixture_F2.py, plot_F2.py; results/stageF2_two_source.json, results/stageF2_mixture.json; stageF2_two_source.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*. Cost: 0 bytes downloaded, 0 paid calls.
