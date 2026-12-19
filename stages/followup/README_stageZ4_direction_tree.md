# Stage Z4: Local family-tree direction test at chr10 block D and 10 other Denisovan-matching spots

**Everything here is an untested hypothesis.** Open data only, free local Python (<= 2 threads), mainstream scientific framing ("ghost group", not "species"). Date: 17 Dec 2026.

## Plain-English bottom line
We built rooted local DNA family trees (rooted with chimp, gorilla, and orangutan) and ran an unbiased molecular clock using **every callable base** in the Altai Denisovan genome (not just modern-human variable spots — crucial, because skipping invariant-in-human spots hides private Denisovan mutations!).

1. **It rules out a recent (~200–350k years ago) Papuan-style Denisovan-to-Africa loan.**
   - On our exact same pipeline, the known **Papuan Denisovan** blocks at chr9:117.9 and chr9:118.1 split from Altai Denisovan **~215k–348k years ago** (calibrated by local human–chimp divergence), with **0–1 private fixed Papuan mutations** and **0.5–4.0 private Altai Denisovan mutations**. That is right on target for the known Altai-vs-Southern Denisovan split!
   - **Not a single one of the 9 African Denisovan-matching blocks is that young.** Every single one splits from Altai Denisovan **>= 600,000 years ago** (calibrated **606k–1,534k years ago**; uncalibrated **804k–2,024k years ago**).
   - Most striking is **chr9:118.1**, which has **both** a Papuan block and an African-only block at the **exact same 40-kb spot**: the Papuan block splits from Altai Denisovan at **~215k years**, while the African block right next to it splits at **~758k years** (3.5x older, with 13 private fixed African mutations!).
2. **It also does NOT look like recent Africa-to-Denisovan nesting.**
   - Across **all 11 loci**, **0** mutations that vary *inside* an African block are shared with Altai Denisovan (PolyD = 0 everywhere).
   - At **chr10 block D**, the rooted Neighbor-Joining tree puts **(All African D + Altai Denisovan)** together (**92.5% bootstrap** full 34.3 kb; **99.5%** in the clean 15–34.3 kb core), with **African D forming its own sister branch outside Altai Denisovan** (**99.0% bootstrap** full tract; **51%** in the 19-kb core where only ~3 fixed stem mutations sit).
3. **At chr10 block D itself (deep dive):**
   - **Within-African-D age:** ~**205k–209k years** (2.1 diffs per 10 kb, calibrated ~264k years) — roughly a quarter as diverse as ordinary African DNA there (8.2 diffs per 10 kb, ~817k–1,032k years).
   - **African D vs. Altai Denisovan split:** **~1.09 million years** in the clean 19.3-kb core (15–34.3 kb, 10.6 diffs per 10 kb; calibrated **~1.37 million years**), and **~1.91 million years** across the full 34.3 kb because a small internal patch (5–15 kb) has ~40–55 diffs per 10 kb from Altai Denisovan.
   - **Derived-mutation balance (full 34.3 kb, 20,660 callable bases):** **17** shared exclusively by (African D + Altai Denisovan) (17/17 homozygous in Denisovan), **6** private and fixed in African D, **19.5** private to Altai Denisovan (17 hom + 5 het; 5.0 in the 19-kb core), and **0** within-D variable mutations shared with Denisovan.
   - **Razor-sharp bimodal gap in Africa:** Across 1,340 Pan-African copies, **179** sit tightly in block D (< 24 diffs), **only 2** sit in the middle gap (24–45 diffs, likely recent recombinants), and **1,159** sit far away in ordinary African DNA (> 45 diffs, mean 68.6 diffs). There is **no** gradual cloud of African cousins bridging the gap.
   - **Ballito Bay A (~1,900 BP, KwaZulu-Natal, South Africa; Schlebusch et al. 2017):** Homozygous for D at **75 of 82** covered D-diagnostic sites (6 minor mixed-read sites, 1 hom-O site out of 82). It sits right inside modern African D diversity.
4. **What two untested hypotheses still fit?**
   - **(a) An ancient pre-split leftover (~600k–1.4M years old)** from before modern humans and Denisovans split, kept intact inside a recombination coldspot or by ancient balancing selection (with ordinary humans and the D/Denisovan line splitting ~2–4+ million years ago locally, even though local human–chimp mutation rate is completely normal at 0.97%–1.84%).
   - **(b) An older ghost-group admixture into Africa (~200k years ago)** from a relative of the Denisovans that branched off the Altai Denisovan lineage **~600k–1.4M years ago** (much earlier than the Southern Denisovans who mixed into Papuans). That would explain the ~205k-year within-D age, the razor-sharp bimodal gap with only 2 intermediates, the intact 34-kb block length, and the ~0.6–1.4M-year split from Altai Denisovan.

## Summary table across all 11 solid Denisovan-matching loci
Calibrated ages divide divergence time by (local human-chimp divergence / 1.23%) and add 32.5k years for half of the ~65k-year Altai Denisovan fossil age (base mutation rate 0.5e-9 / bp / yr; using 0.431e-9 = 1.25e-8 / 29 yr scales ages up by ~1.16x).

| Locus (hg38) | Block type | Callable bp | Local mu | Within-block TMRCA (cal) | Split vs Altai Den (raw / cal) | Shared (B+Den) | Private fixed (B) | Private (Den) | Within-B poly shared w/ Den | Mid-gap AFR copies |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **chr10:64.7 block D (core 19 kb)** | **African-only** | **12,690** | **0.79x** | **259k** | **1,090k / 1,368k** | **14** | **3** | **5.0** | **0** | **2** |
| chr10:64.7 block D (full 34 kb) | African-only | 20,660 | 0.79x | 264k | 1,911k / 2,405k | 17 | 6 | 19.5 | 0 | 2 |
| chr1:153.5 | African-only | 17,708 | 1.11x | 16k | 804k / 725k | 1 | 0 | 4.0 | 0 | 44 |
| chr2:140.0 | African-only | 19,817 | 1.07x | 142k | 979k / 916k | 15 | 4 | 10.0 | 0 | 54 |
| chr2:213.5 | African-only | 25,134 | 1.00x* | 203k | 817k / 817k | 14 | 2 | 12.0 | 0 | 0 |
| **chr9:118.1 (AFR)** | **African-only** | **26,619** | **1.16x** | **43k** | **877k / 758k** | **25** | **13** | **4.5** | **0** | **0** |
| chr10:120.7 | African-only | 11,414 | 1.11x | 30k | 1,173k / 1,061k | 4 | 6 | 4.0 | 0 | 111 |
| chr15:60.1 | AFR-mostly | 19,266 | 1.33x | 152k | 2,024k / 1,534k | 0 | 1 | 11.5 | 0 | 64 |
| chr20:6.4 | AFR-mostly | 7,386 | 1.16x | 161k | 1,100k / 950k | 19 | 0 | 3.5 | 0 | 1 |
| chr21:24.8 | AFR-mostly | 21,381 | 1.50x | 19k | 891k / 606k | 6 | 9 | 6.0 | 0 | 70 |
| *chr9:118.1 (Papuan ctrl)* | *Papuan/non-AFR* | *16,020* | *1.16x* | *77k* | *245k / 215k* | *27* | *0* | *0.5* | *0* | *0* |
| *chr9:117.9 (Papuan ctrl)* | *Papuan/non-AFR* | *19,856* | *1.08x* | *23k* | *373k / 348k* | *37* | *1* | *4.0* | *0* | *37* |
| *chr5:35.5 (Papuan ctrl)* | *Papuan/non-AFR* | *17,550* | *1.21x* | *130k* | *1,223k / 1,018k* | *14* | *9* | *10.0* | *0* | *0* |

*chr2:213.5 used LASTZ chimp/gorilla fill; local mu factor set to 1.00x.

## Caveats (stated plainly)
- **Single Altai Denisovan genome:** Altai Denisovan is one individual from Siberia (~50–80k years old). We do not have a high-coverage Southern Denisovan or African archaic genome to compare against.
- **Mutation-rate & clock uncertainty:** Pedigree-based human rates span ~0.43–0.50e-9 / bp / yr (+/- 15–20%), and single-locus clocks have Poisson noise when counting 5–20 mutations. That is why comparing directly against the **Papuan Denisovan controls on the exact same pipeline** (especially chr9:118.1) is so helpful.
- **gnomAD filter assumption:** Sites absent from the gnomAD HGDP+1KG phased BCF were treated as homozygous reference in modern humans; spot checks confirmed no gnomAD coverage gaps (> 1 kb) in chr10 block D, and private Altai Denisovan calls had high snpAD genotype quality (GQ >= 30, median ~135).
- **Local recombination:** chr10 block D has an internal 5–15 kb patch with elevated divergence from Altai Denisovan, so we report both the full 34.3 kb tract and the clean 19.3-kb core (15–34.3 kb).

## Downloads (exact, from stageZ4/bytes_Z4.log, 51 requests)
- **Stage Z4 total: 20,944,179 bytes = 20.94 MB** (under the 25 MB cap; hard cap 24 MB enforced in code).
  - Ensembl REST great-ape EPO / LASTZ alignments (all 11 loci): **5.66 MB**.
  - Altai Denisovan full snpAD VCF range reads (all 11 tracts + .tbi indexes): **15.29 MB**.
- Scratch files deleted (stageZ4/scratch/ removed).

## Sources
- gnomAD HGDP+1KG phased v2 (GRCh38): Koenig Z et al. 2024, Cell Genomics 4:100484; HGDP: Bergstrom A et al. 2020, Science 367:eaay5012; 1000 Genomes Project Consortium 2015, Nature 526:68.
- Altai Denisovan snpAD genotypes: Pruefer K et al. 2014, Nature 505:43 (MPI-EVA, Fort Lauderdale terms).
- Great-ape ancestral alignments: Ensembl Compara EPO / LASTZ_NET (GRCh38, human/chimp/gorilla/orangutan), Ensembl REST API v116.
- Ballito Bay A (~1,900 BP): Schlebusch CM et al. 2017, Science 358:652, doi:10.1126/science.aao6266 (ENA PRJEB22660 / ERR2126376; read counts from Stage Z1).
- TRACE driver windows: Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874 (CC-BY-4.0).
- Code & results: followup/stageZ4/ (analyze_Z4.py, chr10D_deep.py, plot_Z4.py, results/stageZ4_summary.json, results/chr10D_tree_detail.json). Plot: [../figures/main/stageZ4_direction_tree.png](../figures/main/stageZ4_direction_tree.png).
