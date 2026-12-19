# Stage R: who are the driver loci, and is "a few loci" unusual? (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 06:40–07:10 ET, on the shared box. KB-scale lookups only: **about 0.7 MB in total**. No paid or AI Studio calls. A "ghost group" means an unsampled lineage, not a named species.

**Background.** Stage Q2 found that the Vindija−Denisova excess in Africa-private windows comes from about 10 windows per panel:
- Yoruba: +0.26, falling to +0.02 without the top 10.
- San+Mbuti: +0.25, falling to −0.01 without the top 10.
- Together the two top-10 lists cover 17 windows at 16 loci; four loci are shared between the panels.

## Part 1: annotation of the 17 driver windows (stageR/results/annot_drivers.json)
**Sources:**
- **Genes:** UCSC Genome Browser REST API, hg19 NCBI RefSeq curated, ±500 kb (Kent et al. 2002; O'Leary et al. 2016).
- **Recombination:** UCSC hg19 recombRate track, deCODE sex-averaged, 1-Mb bins (Kong et al. 2002).
- **Liftover to GRCh38:** Ensembl REST /map (Martin et al. 2023). One window, chr20:6.34 Mb, timed out; its position was inferred from the adjacent window's offset.
- **Archaic-like segments in Africans (local copies of open releases already in the project):**
  - TRACE per-haplotype segment labels (Ghost, DEN, NEA) for Yoruba (216 haplotypes) and LWK (198): Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874; Zenodo 10.5281/zenodo.19685110, CC-BY-4.0.
  - TRACE derived sets: shared by all six populations, and Yoruba-only.
  - Durvasula & Sankararaman 2020 ArchIE archaic frequency maps for YRI and MSL: Sci Adv 6:eaax5097, CC BY-NC 4.0 paper; authors' release on github.com/sriramlab/afr_archaic_maps.

| Window (hg19) | Genes within 50 kb / nearest | Recomb. (cM/Mb) | TRACE Yoruba: Ghost / DEN / NEA haplotypes | Notes |
|---|---|---|---|---|
| chr1:153.47 | S100A3–A7 cluster (epidermal differentiation complex, 1q21.3), 32 kb | 0.61 | 0 / **3** / 0 | Yoruba top 10 |
| chr2:140.71 | none (LINC01853 117 kb, LRP1B 269 kb) | 0.38 | 1 / 0 / 0 | San |
| chr2:214.39 | inside SPAG16 | 1.02 | 0 / 0 / 0 | San |
| chr5:35.54 | none (SPEF2 73 kb, PRLR 304 kb, IL7R 312 kb) | 0.75 | 0 / 0 / 0 | Yoruba |
| chr5:104.42 | RAB9BP1 (pseudogene) 5 kb | 0.43 | 0 / 0 / 0 | San |
| chr9:120.65 | none (TLR4 163 kb) | 0.54 | 0 / 0 / **9** | Yoruba; non-African TRACE DEN 18 |
| chr9:120.83 | none (TLR4 343 kb) | 0.54 | 0 / 0 / 0 | Yoruba |
| **chr10:66.44** | gene desert (ANXA2P3 135 kb) | 0.52 | **14 / 6** / 0 | both panels; LWK Ghost 8 |
| **chr10:66.50** | gene desert (ANXA2P3 75 kb) | 0.52 | **7 / 3** / 0 | both panels |
| chr10:122.42 | none (LINC01561 55 kb, PLPP4 63 kb) | 1.55 | **8** / 1 / 0 | San; TRACE Yoruba-only set |
| chr11:127.54 | gene desert (LINC02712 328 kb) | 0.19 | 1 / 0 / 0 | Yoruba; **LWK DEN 11/198**; TRACE Yoruba-only set |
| **chr15:60.02** | BNIP2 38 kb | 1.69 | 2 / 0 / 0 | both panels |
| chr15:60.44 | none (FOXB1 135 kb, ANXA2 194 kb) | 1.69 | **10** / 0 / 0 | San; TRACE Yoruba-only set |
| chr17:37.16 | lncRNA LOC105371767; PLXDC1, FBXO47 within 50 kb | 1.45 | 0 / 0 / 0 | Yoruba; D&S YRI 0.03 |
| **chr20:6.34 / 6.36** | CASC20 42–57 kb (FERMT1 236 kb) | 2.45 | 0–4 / 0 / 0 | both panels |
| chr21:26.19 | LINC01692 18 kb | 0.73 | 0 / 1 / 0 | San |

- **Genes.** Most driver windows sit in gene deserts or next to lncRNAs. Only two contain or nearly touch protein-coding genes: one is inside SPAG16, and one is 32 kb from the S100A cluster. TLR4 is 163–343 kb away, too far to call. No functional claim is made.
- **Recombination.** The median is 0.73 cM/Mb; 10 of 17 windows are below 1 cM/Mb. The genome average is about 1.1–1.2 cM/Mb (deCODE). The loci lean toward low recombination, which is where long, deep haplotypes survive, but not strongly.
- **TRACE Denisovan-like labels in Yoruba.** 5 of 17 windows carry ≥ 1 Yoruba haplotype labelled DEN. At TRACE's genome-wide rate a random 10-kb window would expect about 1.3; binomial p = 0.007.
  - One LWK window (chr11:127.54) has 11 of 198 haplotypes labelled DEN.
  - Caveat: the comparison is against random genomic windows, not against the non-driver Africa-private windows. Those are deep by construction and may carry more labels anyway.
  - The planned comparison against non-driver windows failed: Ensembl REST returned errors for 181 of 194 liftover requests, probably rate limiting. I did not retry (see Rule notes).
- **TRACE "Ghost" labels in Yoruba.** 8 of 17 windows; that is what random windows would give (TRACE labels Ghost in about 2 haplotypes per random 10-kb window). Three windows fall in TRACE's Yoruba-only set; none falls in its shared-by-all set.
- **Durvasula & Sankararaman 2020 ArchIE.** The YRI archaic frequency is 0 at 15 of the 16 mapped windows and 0.03 at one. The genome-wide 95th percentile is 0.04. **So the driver loci are not D&S West-African archaic segments.**
- **Balancing-selection lists were NOT checked.** The open lists exist, but they are MB-scale, beyond the KB-only rule for this stage:
  - BetaScan top-1% scores, Siewert & Voight 2017, Zenodo 10.5281/zenodo.7842399, CC-BY-4.0, 15 MB.
  - Bitarello et al. 2018 (GBE 10:939) supplementary tables.
  - Neither was downloaded; they need an OK.

## Part 2: concentration null in simulations (stageR/sim_R.py, analyze_R.py)
**Design.**
- Re-simulated six stage P configurations without the TRACE caller: Ragsdale 2023; Cousins-like (COUS); COUS5; COUS with 2% Denisovan ghost-group input + 1% human→Neanderthal flow; COUS with 5% + 3% (the best realistic combinations); and COUS with the 2% at 100 ka baseline.
- 120 × 5 Mb per configuration, 720 chunks, seeds md5("R|…"); about 1,050–1,550 deep Africa-private windows per configuration.
- From each pool I drew 4,000 random subsets of **150** and of **87** windows. For each subset: dA, the top-10 share of the positive signal, and the windows-to-zero breakdown point, computed exactly as in stage Q2.

**Results:**

| Model | dA ≥ real by chance (150 / 87 windows) | Top-10 share, chance excesses ≥ +0.20: median (150 / 87); real 0.63 / 0.83 | Breakdown point, chance excesses ≥ +0.20: median [5–95%] (150 / 87); real 12 / 10 |
|---|---|---|---|
| Ragsdale 2023 | 0.0008 / 0.009 | 0.57 / 0.73 (P ≥ real 0.05 / 0.02) | 12 [10–18] / 8 [5–13] |
| COUS + 5% Den / 3% NEA | <0.0003 / 0.009 | 0.59 / 0.78 (P ≥ real 0.37 / 0.26) | 15 [11–21] / 10 [6–15] |
| COUS, COUS5, COUS 2%/1%, COUS kuhl | ≤ 0.0003 everywhere | (0–3 such subsets) | – |

- **Concentration is the normal shape of a chance excess.**
  - Whenever a single-ghost-group model throws up a Vin−Den excess of ≥ +0.20 by chance, it sits in about 10–15 windows, just as in the real data.
  - The real breakdown points (12 and 10) are at the simulated medians: P(k ≤ real) is 0.22–0.82.
  - The real top-10 shares are at the upper end of the simulated range but inside it (P 0.02–0.37).
  - So "driven by a few loci" is **not** itself a sign of a second ghost group. It is what an excess from chance genealogies (incomplete lineage sorting at a few deep loci) looks like.
- **The size is still rare in the simulations** (p about 0.001–0.01). But random subsets of simulated windows vary less than the real data does:
  - Simulated SD of dA is 0.05–0.10, against the real jackknife SEs of 0.12 (Yoruba) and 0.10 (San+Mbuti).
  - Real windows cluster in 1-Mb blocks, and the two panels share loci.
  - Measured against the real SEs, the excess is about 2σ, as in stage P.

## Plain verdict (untested hypothesis)
- **The driver loci:** mostly gene deserts and lncRNA regions, leaning toward low recombination. They are not D&S 2020 West-African archaic segments. Five of 17 carry Yoruba haplotypes that TRACE labels Denisovan-like, more than random windows would, though deep windows in general may do the same.
- **"A few loci" is what chance looks like:** single-ghost-group models produce excesses with the same concentration (breakdown point about 10–15) whenever they produce one at all.
- **Same line vs separate lines: unchanged, essentially even.** The Neanderthal−Denisovan excess was the one real-data statistic that had leaned toward separate lines. After Q2 and R it reads as a modest (about 2σ), locus-concentrated deviation of the kind chance genealogies make. It does not need a second ghost group, and the second-ghost-group simulations (G450 in stage L2) did not produce it either. The verdict rests on the earlier lines of evidence.
- **A small, untested lead remains:** a handful of Yoruba and LWK haplotypes that TRACE labels Denisovan-like at the driver loci.

## Are the free avenues exhausted?
**Yes, for this line (the polarity / Neanderthal−Denisovan statistic).** The Neanderthal-side, Denisovan-side, combined, separate-ghost-group, robustness and concentration checks have all been done. Two small optional items remain, and neither is likely to change the verdict:
1. **Balancing-selection overlap:** BetaScan top-1% file, 15 MB, CC-BY. Needs an OK, since it is beyond KB scale.
2. **TRACE-label background from the non-driver private windows:** needs about 200 Ensembl liftovers done slowly, or a local hg19→hg38 chain of about 0.2 MB.

## Rule notes
- **Ensembl errors:** the liftover loop returned errors for 181 of 194 requests (probably rate limiting). The loop ran to the end before I checked, rather than stopping at the second error. I made no retry, and the analysis that needed it was dropped and is described above.
- **Simulations:** no errors in 720 chunks.
- **Resources:**
  - About 0.7 MB of lookups (UCSC 0.17 MB, Ensembl 0.55 MB), 0 GB of data.
  - Simulations: about 11 min on 4 workers; RAM under 1 GB per worker.
  - Scratch (venv plus simulation JSONs, under 0.5 GB) deleted.

## Files
- **Code:** stageR/{sim_R,analyze_R,plot_R}.py
- **Results:** stageR/results/{annot_rest,annot_drivers,liftover_private_windows,stageR_concentration_null}.json
- **Plot:** [../figures/supporting/stageR_drivers.png](../figures/supporting/stageR_drivers.png)

## Sources
- Kent WJ et al. 2002. Genome Res 12:996 (UCSC Genome Browser).
- O'Leary NA et al. 2016. Nucleic Acids Res 44:D733 (RefSeq).
- Kong A et al. 2002. Nat Genet 31:241 (deCODE map).
- Martin FJ et al. 2023. Nucleic Acids Res 51:D933 (Ensembl).
- Zhang et al. 2026. Science 393 (TRACE), Zenodo 10.5281/zenodo.19685110.
- Durvasula A, Sankararaman S 2020. Sci Adv 6:eaax5097.
- Siewert KM, Voight BF 2017. Mol Biol Evol 34:2996 (BetaScan; not checked).
- Bitarello BD et al. 2018. Genome Biol Evol 10:939 (not checked).
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025. Nat Genet.
- Kelleher J et al. 2016 and Baumdicker F et al. 2022 (msprime).
- Stage L2, N, P and Q READMEs.
