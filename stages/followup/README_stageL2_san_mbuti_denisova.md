# Stage L2: San/Mbuti polarity with the Denisovan and Vindija references (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 03:35–04:20 ET, on the shared box. Everything here is exploratory work on an **untested hypothesis**. A "ghost group" means an unsampled lineage, not a named species. Free tools only; paid or AI Studio calls: 0.

**Question.** Stage L ran the branch-direction test with San+Mbuti as the target, but with Vindija only and only 14 Mb of the scan. Here it is rerun with Denisova **and** Vindija on the same windows, with all TRACE shared_all6 units and the scan blocks, plus a 1-Mb block jackknife.

## Data and licences (all open; same sources as stages K and L)
- **San+Mbuti haplotypes (GRCh38):** gnomAD HGDP+1KG phased v2 BCFs (Koenig et al. 2024). HGDP terms: "freely available with no restrictions on the types of analyses" (Sanger README; Bergström et al. 2020, Science 367:eaay5012).
  - 6 San + 12 Mbuti = 36 haplotypes. Frequencies also come from Biaka, Mandenka, Yoruba-HGDP, 1KG YRI and EUR+EAS.
  - Read with the byte-clipped fetcher (stageL2/bcfrange.py).
- **Ancestral state:** chimpanzee panTro4 base (UCSC hg19ToPanTro4 chain). Liftover: UCSC hg19ToHg38 chain; CpG context from UCSC hg19 sequence.
- **Archaic genotypes (hg19):** Vindija33.19 and Altai Denisovan (Meyer et al. 2012; Prüfer et al. 2017 snpAD re-calls). MPI-EVA's page says the data are "freely available without passwords" and released for public use with a citation request. Both files share one mappability mask, so the same sites are called in both.
- **Regions:** 56 of the 60 stage I scan blocks (52 Mb; 4 had no liftable gnomAD sites), plus all 514 TRACE shared_all6 units.
- **Bytes this stage: 1.517 GB** (pass 1, San+Mbuti haplotypes over all regions: 0.962 GB; pass 2, archaic genotypes over the selected windows: 0.555 GB). It stayed under the 2 GB hard stop. See the table at the end.

## Method
1. Pass 1 fetches San+Mbuti genotypes and other frequencies for all regions. The clade split (pol_I.py, as in stages I and L) and depth ≥ q50 (on the target's own scan diversity) pick the deep 10-kb windows. This does not need archaic genotypes.
2. Pass 2 fetches Vindija and Denisova genotypes **only over the selected windows**. Selected: all 87 Africa-private, all 254 TRACE and a random 144 of 284 shared scan windows (seed 20261217). Plain per-region archaic fetches would have cost about 3 GB.
3. A, N_out/N_H and the paired Vindija−Denisova difference, with a 1-Mb block jackknife (37–184 blocks). CpG sites are dropped and missing archaic genotypes (−1) are excluded. The clade split was reproduced in all 485 windows with both archaics.
4. Simulations (sim_L2.py): the 4 stage I models with a San/Mbuti-like target (a SAN branch at 260 ka, in the Ragsdale model the Nama deme), a Vindija-like and a Denisovan-like genome; 40 × 5 Mb per model; seeds md5("L2|model") for reproducibility.

## Results (San+Mbuti target, q50 windows, 95% CI from the 1-Mb jackknife)
| Window set | n (blocks) | A Denisova | N_out/N_H Den | A Vindija | N_out/N_H Vin | Vin − Den, A |
|---|---|---|---|---|---|---|
| TRACE shared_all6 | 254 (184) | **+0.33 [+0.13, +0.54]** | 2.18 [1.29, 3.07] | +0.30 [+0.12, +0.49] | 2.03 | −0.03 [−0.17, +0.11] |
| Scan shared (144 of 284) | 144 (44) | +0.26 [−0.09, +0.61] | 1.55 [0.42, 2.68] | +0.19 [−0.04, +0.41] | 1.33 | −0.08 [−0.36, +0.21] |
| Scan Africa-private | 87 (37) | **+0.30 [+0.04, +0.56]** | **1.65 [0.70, 2.59]** | **+0.54 [+0.35, +0.74]** | **4.23** | **+0.25 [+0.05, +0.44]** |
| – minor clade also in YRI (≥2%) | 62 (31) | +0.19 [−0.13, +0.52] | 1.26 | +0.50 [+0.25, +0.74] | 3.58 | +0.30 [+0.03, +0.57] |
| – minor clade absent from YRI | 17 (12) | +0.28 [−0.43, +0.98] | 1.66 | +0.46 | 4.00 | +0.19 [−0.23, +0.60] |

The paired N_out/N_H difference (Vin − Den) for Africa-private is +2.59 [−0.06, +5.24].

**Same test in the simulations** (San/Mbuti-like target; Denisova A / Vindija A):

| Model | Shared | Private |
|---|---|---|
| No ghost group | −0.02 / +0.02 | +0.06 / +0.11 |
| Ragsdale stem | +0.12 / +0.10 | +0.09 / +0.15 |
| Cousins-like | +0.29 / +0.30 | **+0.68 / +0.68** |
| G450 | +0.07 / +0.06 | +0.08 / +0.09 |

In every model the simulated Vin−Den difference is between −0.02 and +0.06 for both sets.

## What it means (plain verdict)
- **The stage K result is reproduced with a different target population.**
  - With San+Mbuti as the target, Africa-private windows give A +0.54 with Vindija and +0.30 with Denisova. The Vindija excess is +0.25 [+0.05, +0.44].
  - With Yoruba (stage K) it was +0.26 [+0.02, +0.50].
  - The excess does not depend on which African population is the target. It comes from the Vindija genome or from how Vindija relates to these windows.
  - It is not a Yoruba quirk and not a West-Africa-only feature.
  - The simulations (Vin−Den within −0.02 to +0.06) do not reproduce it; stage M found that gene flow into Neanderthals of 1–10% does not either.
- **With the Denisovan reference, all window sets look alike.** TRACE shared (+0.33), Africa-private (+0.30) and scan-shared (+0.26) are within each other's CIs, for A. They sit between the Ragsdale (+0.09 to +0.12) and Cousins-like (+0.29 to +0.68) simulations. N_out/N_H is 1.65 to 2.18 for all three.
- **Pan-African, again.** 62 of 87 private windows have the minor clade also in YRI. Only 17 are absent in YRI (too few to say more).
- **On "same line vs separate lines": slightly MORE likely the same line,** under the Denisovan reference.
  - Stage K showed that the Africa-private and TRACE-shared windows have the same outgroup strength once Vindija is removed. L2 repeats this in a second target population, with CIs that now include all 254 TRACE windows.
  - The Vindija-only excess in Africa-private windows is unexplained (see stage M), so it stays a flag for follow-up, not a result.
  - This is still an untested hypothesis. The CIs for the Africa-private windows are wide (n = 87).

## Caveats
- Not all deep shared windows were fetched (144 of 284, random), to stay near 1.5 GB.
- The chimpanzee alignment (a single best chain per region) left 6 of 56 scan blocks and 27 of 514 TRACE units with fewer than half of their sites polarised. Those regions contribute fewer windows. This is the same limitation as in stage L.
- 4 of the 60 scan blocks had no liftable sites and are missing (52 of 60 Mb).
- The SAN branch in the Gravel-based simulations (260 ka split, 1e-5 migration with YRI) is a rough sketch. Pooling San and Mbuti mixes two populations.
- In the real data both archaics share one callable mask. In the sims the masks are independent.

## Bytes
| Part | GB |
|---|---|
| gnomAD BCF ranges + chains/UCSC (pass 1) | 0.962 |
| Vindija + Denisova over selected windows, indexes (pass 2) | 0.555 |
| **Total** | **1.517** |

## Files
- **Code:** stageL2/{fetch_L2,select_L2,fetch_L2b,sim_L2,analyze_L2,lib_L2,plot_L2}.py (+ bcfrange.py)
- **Results:** stageL2/results/stageL2_san_mbuti_denisova.json, stageL2_windows_selected.json; byte logs stageL2/bytes_L.log (pass 1) and bytes_L2.log (pass 2)
- **Plot:** [../figures/supporting/stageL2_polarity.png](../figures/supporting/stageL2_polarity.png)

## Sources
- Bergström A et al. 2020. Science 367:eaay5012.
- Koenig Z et al. 2024. Genome Res (gnomAD HGDP+1KG).
- Meyer M et al. 2012. Science 338:222.
- Prüfer K et al. 2017. Science 358:655.
- The 1000 Genomes Project Consortium 2015. Nature 526:68.
- UCSC Genome Browser (Kent WJ et al. 2002; panTro4: Chimpanzee Sequencing and Analysis Consortium 2005).
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025.
- Schlebusch CM et al. 2017. Science 358:652.
- msprime (Kelleher 2016; Baumdicker 2022).
- Durvasula A & Sankararaman S 2020. Sci Adv 6:eaax5097.
- Zhang et al. 2026. Science 393 (TRACE; being checked).
