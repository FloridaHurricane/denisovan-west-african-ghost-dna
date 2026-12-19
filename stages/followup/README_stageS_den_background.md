# Stage S: TRACE Denisovan-like label background for Africa-private windows (17 Dec 2026, ~09:20 ET)

**UNTESTED HYPOTHESIS work.** "Ghost group" means an unsampled archaic population, not a species.

## Question
Stage R found that the driver windows of the Vindija-minus-Denisova excess carry Yoruba haplotypes that TRACE labels Denisovan-like (DEN) more often than random windows do. The open caveat was that deep windows in general might do the same. Here all 150 Yoruba Africa-private windows and 87 San+Mbuti private windows were lifted hg19->hg38 locally, using the UCSC chain (0.225 MB). Lifting worked for 150/150 and 87/87. Each window was then compared with two backgrounds: 5,000 random 10-kb windows across the genome, and 3,000 nearby windows, offset 100-500 kb from each private window.

## Results: share of windows with at least 1 Yoruba haplotype labelled DEN (TRACE t15000, 216 haplotypes)
| Set | DEN windows | % | P (vs nearby) |
|---|---|---|---|
| Random, genome-wide | 149/5000 | 3.0 | - |
| Nearby windows | 142/3000 | 4.7 | - |
| Driver windows (Yoruba set) | 4/14 | 28.6 | 0.003 |
| Non-driver private | 8/136 | 5.9 | 0.32 |
| All Yoruba private | 12/150 | 8.0 | 0.05 |
| d_XY terciles low/mid/high | 5/1/6 of 50 | 10/2/12 | 0.09/0.91/0.03 |
| San+Mbuti private | 8/87 | 9.2 | 0.05 |

- Mean per-window Vin-Den score: 7.7 for DEN-labelled windows vs 0.74 for the others. This is partly circular, because the drivers were picked on that score.
- Ghost and NEA labels at private windows match the background: Ghost 51% vs 50% nearby, NEA 7.3% vs 5.6%.
- LWK DEN labels appear at 3 of 150 private windows.
- **Caveat on clustering:** 3 of the 4 DEN driver windows sit in a single cluster at chr10:66.44-66.56 Mb (hg19). A neighbouring non-driver window there is also DEN-labelled. The other two DEN driver windows are chr1:153.47 Mb and chr10:122.42 Mb, the latter with 1 haplotype. Counted by locus, the enrichment rests on about 2-3 loci, so the p-values above overstate it.

## Plain verdict
- The caveat is ruled out. Deep private windows in general are **not** much richer in Denisovan-like labels (5.9% vs 4.7%).
- The DEN enrichment belongs to the driver loci, and mostly to one chr10 cluster.
- This does not separate "two ghost groups" from "one deep source". Odds stay about even.
- It gives one concrete, untested lead: the chr10:66.4-66.6 Mb (hg19) haplotypes.

## Files and costs
- Code: stageS/den_background_S.py and stageS/plot_S.py.
- Results: stageS/results/stageS_den_background.json.
- Plot: [../figures/supporting/stageS_den_background.png](../figures/supporting/stageS_den_background.png).
- Download: 0.225 MB (UCSC chain, deleted after use). 0 AI Studio calls. Zenodo retry: timed out (not 403), accepted, no workaround.

## Sources
- UCSC liftOver chain hg19ToHg38 (Kent WJ et al. 2002, Genome Res 12:996; Hinrichs AS et al. 2006, Nucleic Acids Res 34:D590).
- Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874; Zenodo 10.5281/zenodo.19685110 (CC-BY-4.0).
- Durvasula A, Sankararaman S 2020, Sci Adv 6:eaax5097.
- Pruefer K et al. 2017, Science 358:655.
- Stage Q2 and R READMEs.
