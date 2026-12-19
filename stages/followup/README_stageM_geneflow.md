# Stage M: can human-to-Neanderthal gene flow explain the Vindija-minus-Denisova excess? (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 03:30–04:15 ET, on the shared box. Everything here is exploratory work on an **untested hypothesis**. A "ghost group" means an unsampled lineage, not a named species. Simulations only: no downloads, no paid or AI Studio calls.

**Question.** Stage K found that the Africa-private windows look much more outgroup-like with Vindija as the archaic reference (A +0.60) than with the Altai Denisovan (+0.34): a paired difference of +0.26 (95% CI +0.02 to +0.50). One suggested cause is gene flow from early modern humans into Neanderthals, which the Denisovan lineage would not carry. Does simulated gene flow of the debated size and timing reproduce it?

## Design (stageM/sim_M.py)
- **Models (single source, no West-Africa-only ghost group):** (1) no ghost group (stage B/I baseline); (2) Ragsdale et al. 2023 merger-with-stem-migration; (3) Cousins-like (ghost split 1.5 Ma, 20% admixture at 300 ka into all modern humans).
- **Gene flow:** a forward-time pulse from the early-modern-human lineage into the Vindija/Neanderthal lineage, entering after the Denisovan split (420 ka), so the Denisovan does not carry it.
  - In the Ragsdale model the source is deme stem1E.
  - In the Gravel-based models it is the Yoruba lineage.
  - Timing 200, 250 and 290 ka (a 300 ka tie with the Cousins-like admixture event was avoided).
  - Size 1%, 3% and 10%.
  - "none" removes all human→Neanderthal flow.
  - "2% @100 ka" is the stage B/K baseline (Kuhlwilm et al. 2016).
  - One diagnostic run at 30% (250 ka) lies far outside the debated range. It only shows whether the mechanism can produce the signal at all.
- **Samples:** 108 Yoruba-like diploids, 25 CEU + 25 CHB, one Vindija-like and one Altai-Denisovan-like genome. The Denisovan splits from the Neanderthal lineage at 420 ka, has Ne 2,500 and is sampled at 70 ka. Calls are masked to 69% (Vindija) and 65% (Denisova).
- **Replication:** 30 × 5 Mb per configuration (150 Mb). Seeds are md5("M|model|config")·1000 + replicate, so reruns are reproducible.
- **Statistics:** the stage I/K code (pol_I.py) on the same window definitions: A, N_out/N_H, Africa-private (EUR+EAS frequency <1%) vs shared (≥2%), depth ≥ q50. The paired difference Vindija−Denisova uses a delete-one-chunk jackknife.
- **D&S-style gap PROXY:** the real gap uses TRACE tracts, which the sims cannot tag with the stage D proxy in this budget. The proxy is the high-frequency excess (Yoruba derived >80% ÷ 20–80%) in shared deep windows minus all other 50-kb windows, for all sites, Vindija-derived sites and Denisova-derived sites. It shows how the archaic filter behaves, not the actual TRACE gap.

## Results
Real reference (stage K, Yoruba target): Africa-private A Den +0.34, Vin +0.60, **Vin−Den +0.26 [+0.02, +0.50]**; N_out/N_H Den 1.88, Vin 3.49; TRACE shared Vin−Den −0.11 [−0.22, −0.01]; D&S-style gap Denisova-filtered −0.19, Vindija-filtered −0.33, unfiltered −0.06.

| Model | Gene flow | Africa-private n | A Den | A Vin | Vin−Den dA (SE) | N_out/N_H Den / Vin | Shared dA | Gap proxy: unfilt / Vin / Den |
|---|---|---|---|---|---|---|---|---|
| No ghost group | none | 246 | -0.12 | -0.16 | -0.05 (0.05) | 0.62 / 0.64 | -0.05 | -0.14 / -0.36 / -0.42 |
| No ghost group | 2% @100 ka (baseline) | 249 | -0.02 | -0.07 | -0.05 (0.06) | 0.66 / 0.78 | -0.07 | -0.15 / -0.39 / -0.40 |
| No ghost group | 1% @200 ka | 227 | +0.01 | -0.13 | -0.14 (0.06) | 0.78 / 0.67 | -0.06 | -0.10 / -0.38 / -0.37 |
| No ghost group | 3% @200 ka | 244 | -0.11 | -0.09 | +0.01 (0.07) | 0.63 / 0.73 | -0.00 | -0.14 / -0.41 / -0.38 |
| No ghost group | 10% @200 ka | 229 | -0.08 | -0.05 | +0.02 (0.07) | 0.76 / 0.90 | -0.03 | -0.14 / -0.39 / -0.35 |
| No ghost group | 1% @250 ka | 237 | -0.07 | -0.18 | -0.11 (0.08) | 0.64 / 0.63 | -0.11 | -0.08 / -0.24 / -0.29 |
| No ghost group | 3% @250 ka | 242 | +0.04 | -0.10 | -0.13 (0.06) | 0.82 / 0.69 | -0.02 | -0.12 / -0.34 / -0.40 |
| No ghost group | 10% @250 ka | 262 | -0.10 | -0.10 | -0.00 (0.07) | 0.66 / 0.75 | +0.00 | -0.08 / -0.35 / -0.30 |
| No ghost group | 1% @290 ka | 240 | -0.14 | -0.09 | +0.05 (0.06) | 0.60 / 0.73 | -0.07 | -0.13 / -0.38 / -0.35 |
| No ghost group | 3% @290 ka | 254 | +0.00 | -0.09 | -0.09 (0.06) | 0.74 / 0.77 | -0.06 | -0.16 / -0.46 / -0.44 |
| No ghost group | 10% @290 ka | 264 | -0.07 | -0.16 | -0.09 (0.07) | 0.65 / 0.65 | -0.09 | -0.13 / -0.35 / -0.30 |
| No ghost group | 30% @250 ka (diagnostic) | 227 | +0.07 | +0.10 | +0.04 (0.06) | 0.83 / 1.24 | +0.06 | -0.13 / -0.39 / -0.37 |
| Ragsdale stem | none | 359 | +0.24 | +0.22 | -0.02 (0.04) | 1.39 / 1.14 | -0.01 | -0.07 / -0.22 / -0.20 |
| Ragsdale stem | 1% @200 ka | 369 | +0.22 | +0.29 | +0.07 (0.05) | 1.08 / 1.15 | -0.00 | -0.10 / -0.33 / -0.34 |
| Ragsdale stem | 3% @200 ka | 375 | +0.30 | +0.33 | +0.03 (0.05) | 1.48 / 1.65 | -0.04 | -0.06 / -0.28 / -0.18 |
| Ragsdale stem | 10% @200 ka | 346 | +0.28 | +0.36 | +0.08 (0.07) | 1.40 / 1.51 | +0.07 | -0.07 / -0.23 / -0.25 |
| Ragsdale stem | 1% @250 ka | 380 | +0.33 | +0.30 | -0.03 (0.06) | 1.42 / 1.37 | +0.01 | -0.10 / -0.37 / -0.38 |
| Ragsdale stem | 3% @250 ka | 368 | +0.16 | +0.22 | +0.06 (0.04) | 1.19 / 1.43 | -0.03 | -0.06 / -0.19 / -0.22 |
| Ragsdale stem | 10% @250 ka | 385 | +0.38 | +0.44 | +0.05 (0.05) | 1.53 / 1.97 | +0.06 | -0.07 / -0.26 / -0.25 |
| Ragsdale stem | 1% @290 ka | 402 | +0.24 | +0.19 | -0.05 (0.05) | 1.44 / 1.22 | -0.01 | -0.03 / -0.16 / -0.17 |
| Ragsdale stem | 3% @290 ka | 390 | +0.25 | +0.28 | +0.03 (0.06) | 1.12 / 1.20 | -0.03 | -0.07 / -0.27 / -0.27 |
| Ragsdale stem | 10% @290 ka | 346 | +0.23 | +0.33 | +0.10 (0.04) | 1.44 / 1.60 | +0.03 | -0.07 / -0.25 / -0.29 |
| Ragsdale stem | 30% @250 ka (diagnostic) | 385 | +0.26 | +0.52 | +0.26 (0.05) | 1.19 / 2.70 | +0.08 | -0.04 / -0.17 / -0.13 |
| Cousins-like | none | 278 | +0.45 | +0.29 | -0.16 (0.05) | 1.42 / 1.34 | -0.03 | -0.18 / -0.45 / -0.44 |
| Cousins-like | 2% @100 ka (baseline) | 269 | +0.42 | +0.40 | -0.03 (0.03) | 1.52 / 1.47 | -0.03 | -0.17 / -0.39 / -0.41 |
| Cousins-like | 1% @200 ka | 300 | +0.41 | +0.41 | -0.01 (0.05) | 1.55 / 1.63 | -0.04 | -0.15 / -0.39 / -0.38 |
| Cousins-like | 3% @200 ka | 264 | +0.49 | +0.41 | -0.08 (0.04) | 1.70 / 1.69 | -0.05 | -0.15 / -0.38 / -0.39 |
| Cousins-like | 10% @200 ka | 291 | +0.46 | +0.49 | +0.04 (0.05) | 1.48 / 1.88 | -0.02 | -0.18 / -0.41 / -0.44 |
| Cousins-like | 1% @250 ka | 265 | +0.54 | +0.43 | -0.12 (0.04) | 1.85 / 1.51 | +0.00 | -0.13 / -0.41 / -0.39 |
| Cousins-like | 3% @250 ka | 299 | +0.41 | +0.33 | -0.08 (0.05) | 1.44 / 1.44 | +0.00 | -0.15 / -0.34 / -0.37 |
| Cousins-like | 10% @250 ka | 269 | +0.58 | +0.56 | -0.01 (0.04) | 1.63 / 1.92 | -0.02 | -0.17 / -0.40 / -0.42 |
| Cousins-like | 1% @290 ka | 297 | +0.42 | +0.46 | +0.04 (0.04) | 1.38 / 1.51 | -0.01 | -0.15 / -0.35 / -0.32 |
| Cousins-like | 3% @290 ka | 260 | +0.42 | +0.39 | -0.03 (0.04) | 1.45 / 1.50 | -0.01 | -0.19 / -0.47 / -0.43 |
| Cousins-like | 10% @290 ka | 276 | +0.46 | +0.40 | -0.06 (0.04) | 1.62 / 1.60 | -0.06 | -0.16 / -0.35 / -0.33 |
| Cousins-like | 30% @250 ka (diagnostic) | 268 | +0.49 | +0.29 | -0.20 (0.07) | 1.63 / 1.61 | -0.01 | -0.16 / -0.36 / -0.38 |


**Pooled over the three timings (Africa-private Vin−Den A, ±1 SE):**

| Gene flow | No ghost group | Ragsdale stem | Cousins-like |
|---|---|---|---|
| none | −0.05 ± 0.06 | −0.02 ± 0.05 | −0.16 ± 0.05 |
| 1% | −0.07 ± 0.04 | 0.00 ± 0.03 | −0.03 ± 0.03 |
| 3% | −0.07 ± 0.04 | +0.04 ± 0.03 | −0.06 ± 0.03 |
| 10% | −0.03 ± 0.04 | **+0.08 ± 0.03** | −0.01 ± 0.03 |
| 30% (250 ka only, diagnostic) | +0.04 ± 0.06 | **+0.26 ± 0.05** | −0.20 ± 0.07 |

## What it means (plain verdict)
- **Gene flow in the debated 1–10% range does not reproduce +0.26.**
  - Pooled Vin−Den in Africa-private windows is −0.07 to +0.08 in every model.
  - The largest single configuration is Ragsdale at 10% and 290 ka, at +0.10.
  - Timing hardly matters; 290 ka is slightly the most effective.
  - Only the 30% diagnostic in the Ragsdale model gives +0.26, with N_out/N_H rising by about +1.5, close to the real +1.6.
  - So the mechanism can work, but only at a size above the range discussed in the literature (Kuhlwilm et al. 2016; Posth et al. 2017; Petr et al. 2020; Harris et al. 2023, whose estimates and dates differ).
  - The real +0.26 has a wide CI (+0.02 to +0.50). The 10% Ragsdale result sits at its lower edge, so partial explanation by gene flow is possible but not shown.
- **The Cousins-like model does not produce a Vindija excess at all.** It already gives strong outgroup polarity with both archaics. Added gene flow does nothing, or slightly lowers Vin−Den.
- **The no-ghost model never gets near the real polarity levels** (A about 0 with either archaic), as in stage I.
- **The D&S-style gap proxy is unaffected.**
  - Vindija-derived and Denisova-derived filters give the same value in every model, within about 0.05, with or without gene flow.
  - The filter effect (about −0.2 to −0.4 relative to unfiltered) appears even with no gene flow.
  - So gene flow does not explain why the real filtered gap is more negative with Vindija (−0.33) than with Denisova (−0.19), though that real difference is itself within the CIs.
  - This is a proxy, not TRACE tracts.
- **On "same line vs separate lines": this stage moves the answer slightly toward "less likely same line" than stage K left it, but does not reverse it.**
  - Stage K's reading was that the extra Vindija strength in Africa-private windows is a Vindija artifact, which favoured one line.
  - The usual artifact (human→Neanderthal gene flow at 1–10%) cannot produce it. It leaves the excess unexplained, apart from a large 30% flow in a Ragsdale-type model.
  - With the Denisovan reference the TRACE-shared and Africa-private windows still look alike (see stage L2), which still favours one line.
  - This is still an untested hypothesis.

## Caveats
- The gene-flow source and the Denisovan branch (420 ka split, Ne 2,500, no Denisovan gene flow in or out) are rough sketches, not fits.
- The Ragsdale model has no ghost group; its deep structure comes from the stem demes.
- Sampling noise: SE of Vin−Den is about 0.04–0.07 per configuration; pooled values are about 0.03–0.04.
- The gap proxy uses windows, not matched controls or TRACE tracts.
- Only a Neanderthal-ward flow from the African lineage was modelled. Gene flow from stem2, from several sources, or into the common Neanderthal–Denisovan ancestor was not.
- Calls were masked at random in the sims, but in the real data both archaics share one mask.

## Files
- **Code:** stageM/{sim_M,analyze_M,plot_M}.py
- **Results:** stageM/results/stageM_geneflow.json, stageM/table_M.md
- **Plot:** stageM_geneflow.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*

## Sources
- Kuhlwilm M et al. 2016. Nature 530:429 (human→Neanderthal gene flow).
- Posth C et al. 2017. Nat Commun 8:16046.
- Petr M et al. 2020. Science 369:1653.
- Harris DN et al. 2023. Curr Biol 33:4905 (modern-human ancestry in Neanderthals); numbers not re-read for this stage.
- Prüfer K et al. 2017. Science 358:655.
- Meyer M et al. 2012. Science 338:222.
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025.
- Gravel S et al. 2011. PNAS 108:11983.
- Kelleher J et al. 2016 and Baumdicker F et al. 2022 (msprime); demes (Gower et al. 2022).
- Durvasula A & Sankararaman S 2020. Sci Adv 6:eaax5097.
- Zhang et al. 2026. Science 393 (TRACE; being checked).
