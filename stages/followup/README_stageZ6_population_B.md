# Stage Z6: Population B check at Chromosome 10 block D

**Everything here is an untested hypothesis.** Open data only, free local Python (<= 2 threads), mainstream scientific framing. Date: 17 Dec 2026.

## Plain-English bottom line
We tested whether the **ordinary African DNA versions** at our Chromosome 10 spot (`hg19 chr10:66,424,408–66,458,668`, 34.3 kb; `hg38 chr10:64,664,651–64,698,911`) came in through **Population B** from the Cousins, Scally & Durbin (2025) two-population model, while our Denisovan-matching **D version** came down the Population A line.

**Answer: No — the exact opposite happened.**
1. **Ordinary African versions sit right next to BOTH Neanderthals (Vindija and Altai) — completely normal Population A human DNA.**
   - Split between Ordinary Africans and Vindija Neanderthal: **1.14 million years** in the clean 19.3-kb core (**1.40 million years** across the full 34.3 kb; uncalibrated 0.97 / 1.11 Ma).
   - Split between Ordinary Africans and Altai Neanderthal: **1.15 million years** in the core (**1.38 million years** full 34.3 kb; uncalibrated 0.97 / 1.11 Ma).
   - Ordinary Africans' own common ancestor (average pairwise age): **857,000 years** in the core (**1.02 million years** full 34.3 kb; uncalibrated 721k / 810k; 95th percentile of pairs 1.40–1.59 Ma).
   - **Smoking gun from new mutations:** Out of **28** new mutations carried by Ordinary Africans and absent in D and Altai Denisovan (full 34.3 kb), **27 out of 28 are shared with Neanderthals** (23 of 24 in the clean core). Only **1** is private to Ordinary Africans (where a Population B branch should have had many private mutations absent in Neanderthals).
2. **African D + Altai Denisovan are the oddball — sitting together on an ultra-deep ~4.2 to 5.5 million-year branch away from BOTH Ordinary humans AND Neanderthals.**
   - Ordinary African vs. African D: **4.79 million years** in the core (**4.19 million years** full 34.3 kb; uncalibrated 4.03 / 3.32 Ma).
   - Ordinary African vs. Altai Denisovan: **5.31 million years** in the core (**5.47 million years** full 34.3 kb; uncalibrated 4.48 / 4.33 Ma).
   - African D vs. Vindija / Altai Neanderthal: **4.82 / 4.80 million years** in the core (**4.28 / 4.25 million years** full 34.3 kb).
   - Altai Denisovan vs. Vindija Neanderthal: **5.16 million years** in the core (**5.47 million years** full 34.3 kb).
   - African D vs. Altai Denisovan (each other): **1.29 million years** in the core (**2.41 million years** full 34.3 kb; uncalibrated 1.09 / 1.91 Ma).
   - **Shared new mutations:** African D and Altai Denisovan share **17** new mutations (14 in the core) that are absent in both Ordinary Africans and both Neanderthals (**0** shared with Neanderthals; **0** shared by Ordinary + Denisovan).
3. **Fair baseline across 39 random 34.3-kb African windows (40 tested; 1 had 0 callable bases in Ensembl EPO):**
   - Ordinary Africa own diversity: median **822,000 years** (middle half 662k–964k; max 2.24 Ma). chr10 Ordinary Africa (857k–1.02M) is **dead average**.
   - Ordinary Africa vs. Vindija Neanderthal: median **1.40 million years** (middle half 1.05–1.74 Ma; 95th percentile 2.30 Ma; max 3.79 Ma; 41% are >=1.5 Ma). chr10 Ordinary Africa vs. Neanderthal (1.14–1.40M) is **dead average**.
   - Ordinary Africa vs. Altai Denisovan: median **1.40 million years** (middle half 1.20–1.76 Ma; 95th percentile 2.44 Ma; max **3.56 Ma**; 46% are >=1.5 Ma, only 2.6% >=3.0 Ma). chr10's **5.31–5.47 million years** is **older than every single one of the 39 random windows (39/39)**.
   - Altai Denisovan vs. Vindija Neanderthal: median **752,000 years** (middle half 653k–1.34 Ma; 95th percentile 1.98 Ma; max **3.61 Ma**). chr10's **5.16–5.47 million years** is **older than every single one of the 39 random windows (39/39)**.

## Verified Cousins, Scally & Durbin (2025) model & per-region data check
- **Paper verified:** Cousins T, Scally A, Durbin R (2025), *"A structured coalescent model reveals deep ancestral structure shared by all modern humans"*, *Nature Genetics* 57:856–864, doi:10.1038/s41588-025-02117-1 (`cobraa` method).
- **Verified model details (from Nature Genetics abstract):** Two ancestral populations diverged **~1.5 million years ago** and rejoined in an admixture event **~300,000 years ago** in an **~80% (Population A) : 20% (Population B)** ratio. Population A experienced a strong bottleneck after splitting, and regions of majority (Population A) ancestry correlate strongly with human–Neanderthal and human–Denisovan divergence, indicating Population A was also ancestral to Neanderthals and Denisovans.
- **Per-region local-ancestry data check:** Yes, Cousins et al. released per-region `cobraa-path` decoding files for 26 1000 Genomes populations (1 sample per population, chromosomes 1–22) on Zenodo under CC-BY-4.0:
  - v2 (`10.5281/zenodo.15652743`): `human_ancestral_structure_v2.tar.gz` = **48.7 GB** (48,701.63 MB) monolithic archive.
  - v1.1 (`10.5281/zenodo.10829577`): `human_ancestral_structure.tar.gz` = **4.18 GB** (4,180.5 MB) monolithic archive (which the v2 README notes had truncated marginal decoding files).
  - Neither archive fits our <=500 MB per-region cap (or <=2 GB stage cap), and no standalone per-chromosome or summary BED/TSV files exist on Zenodo or the `trevorcousins/cobraa` GitHub repo. Therefore, we did not download them.

## Exact chr10 molecular-clock numbers
Clock matches Stage Z4: mutation rate `0.5e-9 / bp / yr`, scaled by local human–chimp divergence (`hc_fac = local d_HC / 0.0123`), with fossil ages Altai Denisovan = 65k yrs, Vindija 33.19 Neanderthal = 52k yrs, Altai Neanderthal = 122k yrs. All 3 archaics required to be callable at `GQ >= 30` with `>= 2` great apes agreeing on the ancestral base.

| Pair / Comparison | Clean 19.3-kb core (15–34.3 kb, L=12,684, hc=0.842) **Calibrated** | Core Uncal | Full 34.3 kb (0–34.3 kb, L=20,657, hc=0.792) **Calibrated** | Full Uncal | 39-window random baseline median (IQR; max) |
|---|---:|---:|---:|---:|---:|
| Ordinary Africa vs. Vindija Neanderthal | **1,142k** | 966k | **1,398k** | 1,112k | 1,396k (1,050k–1,736k; max 3,787k) |
| Ordinary Africa vs. Altai Neanderthal | **1,147k** | 975k | **1,383k** | 1,107k | — |
| Ordinary Africa own diversity (TMRCA) | **857k** | 721k | **1,023k** | 810k | 822k (662k–964k; max 2,240k) |
| African D own diversity (TMRCA) | **243k** | 205k | **265k** | 210k | — |
| African D vs. Altai Denisovan | **1,289k** | 1,090k | **2,406k** | 1,912k | — |
| Ordinary Africa vs. African D | **4,790k** | 4,032k | **4,190k** | 3,317k | — |
| Ordinary Africa vs. Altai Denisovan | **5,315k** | 4,479k | **5,466k** | 4,335k | 1,398k (1,202k–1,761k; max 3,562k) |
| African D vs. Vindija Neanderthal | **4,816k** | 4,058k | **4,278k** | 3,393k | — |
| African D vs. Altai Neanderthal | **4,805k** | 4,054k | **4,252k** | 3,379k | — |
| Altai Denisovan vs. Vindija Neanderthal | **5,163k** | 4,355k | **5,470k** | 4,343k | 752k (653k–1,344k; max 3,614k) |

## Honest verdict
- **Population B hypothesis for Ordinary African versions: Ruled out.** Ordinary Africans sit squarely inside the normal Population A / Neanderthal branch, with dead-average age and diversity and 27 of 28 new mutations shared with Neanderthals.
- **What actually stands out:** **D + Altai Denisovan** together form an ultra-deep (~4.2–5.5 million-year) outlier branch that beats all 39 random windows and is ~3x older than Cousins et al.'s ~1.5-million-year Population A/B split. That points either to an ultra-old pre-split polymorphism retained in both Africa and Denisovans (for example via balancing selection or low shuffling) or to a much older (>1–4 million-year) "super-archaic" branch of the kind already documented in Denisovans (Prüfer 2014; Hubisz 2020; Rogers 2020) — still an untested hypothesis, and the genome-wide count remains the tiebreaker for whether this happens once by luck or hundreds of times.

## Downloads (exact, from `stageZ6/bytes_Z6.log`, 288 requests)
- **Stage Z6 total: 128,531,726 bytes = 128.53 MB** (6.4% of the 2 GB cap).
  - gnomAD HGDP+1KG phased BCF + MPI-EVA Altai Denisovan, Vindija 33.19, and Altai Neanderthal snpAD VCF streams & indexes: **110,694,967 bytes (110.69 MB)**.
  - Ensembl REST 4-ape EPO alignments (40 random windows): **17,836,759 bytes (17.84 MB)**.
- Scratch files (`stageZ6/scratch/`) deleted; kept files < 1 MB.

## Sources
- Cousins T, Scally A, Durbin R (2025), *Nature Genetics* 57:856–864, doi:10.1038/s41588-025-02117-1; Zenodo `10.5281/zenodo.15652743` (CC-BY-4.0) & `10.5281/zenodo.10829577`.
- gnomAD HGDP+1KG phased v2 (GRCh38): Koenig Z et al. 2024, *Cell Genomics* 4:100484; HGDP: Bergström A et al. 2020, *Science* 367:eaay5012; 1000 Genomes Project Consortium 2015, *Nature* 526:68.
- Altai Denisovan, Vindija 33.19 & Altai Neanderthal snpAD genotypes: Prüfer K et al. 2014 (*Nature* 505:43) & 2017 (*Science* 358:655), MPI-EVA (Fort Lauderdale terms).
- Great-ape ancestral alignments: Ensembl Compara EPO (GRCh38, human/chimp/gorilla/orangutan), Ensembl REST API.
- Code & results: `followup/stageZ6/` (`chr10_popB.py`, `baseline_40.py`, `plot_Z6.py`, `results/chr10_popB.json`, `results/baseline_40.json`). Plot: [../figures/main/stageZ6_population_B.png](../figures/main/stageZ6_population_B.png).
