# Follow-up 2: why is chr10 block D so divergent? (17 Dec 2026) — untested hypotheses

The earlier check (b) found that plain shared-ancestry simulations never produced a 34-kb stretch as divergent as chr10 block D. Block D has 34.15 differences per 10 kb between its D version and the ordinary African version; the earlier simulation maximum was 29.4. This stage tests two explanations: (1) structured ancestry or a long-separated ghost group, and (2) a locally higher mutation rate. Everything here is an **untested hypothesis**, uses open data only, and was run in Python. No AI Studio or paid models were used.

Chart: `followup2_blockD_extreme_tail.png`

## Part 1 — simulations

**Setup, the same as check (b):** msprime; 150 runs of 5 Mb per model (750 Mb); 0.68 cM/Mb; real sample sizes of 1,322 African and 2,992 non-African copies, plus 1 Denisovan and 3 Neanderthals; the same 34-kb sliding windows (17-kb step); the same Africa-only rule (at most 1.5% of non-African copies); the same clustering; and the same archaic classification (Den / DenLean / Nea / NeaLean / Both / Neither). "Deep" means at least 20 differences per 10 kb.

**Models:**
- **Plain shared ancestry (baseline):** the Stage Z11 history, rerun with new seeds.
- **Ragsdale et al. 2023:** their published Demes files from the Nature supplementary data, used as published: the continuous-migration model, the merger model with stem migration, and their single-origin model for comparison. For these, the African samples come from MSL (Mende, West Africa) and the non-African samples from GBR. A Denisovan branch was added, splitting from the Neanderthal branch at 430 ka.
- **Cousins, Scally & Durbin 2025:** two ancestral populations split about 1.5 Ma and merged about 290 ka, with about 80% of ancestry from the majority population A and 20% from B. No machine-readable parameter file was found: the Zenodo record holds decoding files (4.2 GB, not downloaded). So the split time, merger time and 80:20 ratio are the published values, and B's size (about 39,000) and A's size history were read off Fig. 4b. A drops to about 2,000 just after the split and rises to about 24,000 by 300 ka. This structure was placed on the Stage Z11 backbone, with the archaics branching from A at 650 ka.
- **Ghost-group models:** the Stage Z11 history plus an African ghost group (size 5,000) that split from the human line and later mixed back into Africans:
  - split 2 Ma, 5% at 200 ka
  - split 1.5 Ma, 10% at 100 ka
  - split 3 Ma, 3% at 300 ka
  - split 5 Ma, 1% at 500 ka

**Results.** "Per genome" counts merge overlapping windows into stretches and scale 750 Mb up to 2.8 Gb.

| model | max divergence, Africa-only, any type | max divergence, Africa-only Denisovan-type | stretches ≥34.15, Africa-only | types of those windows (both / neither / Neanderthal-type / Denisovan-type) | Denisovan-type ≥34.15, Africa-only | ...and frequency 10–15% | per genome: ≥34.15, any type | per genome: ≥34.15, Denisovan-type | per genome: deep Denisovan / Neanderthal / neither |
|---|---|---|---|---|---|---|---|---|---|
| Plain shared ancestry (baseline, Z11) | 31.12 | 31.12 | 0 | 0 / 0 / 0 / 0 | 0 | 0 | 0.0 | 0.0 | 100.8 / 63.5 / 3.7 |
| Ragsdale 2023 continuous migration | 22.4 | 22.4 | 0 | 0 / 0 / 0 / 0 | 0 | 0 | 0.0 | 0.0 | 3.7 / 0.0 / 0.0 |
| Ragsdale 2023 merger + stem migration | 27.7 | 23.83 | 0 | 0 / 0 / 0 / 0 | 0 | 0 | 0.0 | 0.0 | 123.2 / 63.5 / 14.9 |
| Ragsdale 2023 single origin | 25.23 | 20.57 | 0 | 0 / 0 / 0 / 0 | 0 | 0 | 0.0 | 0.0 | 3.7 / 3.7 / 0.0 |
| Cousins et al. 2025 split 1.5 Ma, merge 290 ka, 80:20 | 34.34 | 30.96 | 1 | 1 / 0 / 0 / 0 | 0 | 0 | 3.7 | 0.0 | 339.7 / 410.7 / 306.1 |
| Ghost group split 2 Ma, 5% at 200 ka | 37.17 | 35.58 | 14 | 13 / 0 / 1 / 2 | 2 | 0 | 52.3 | 7.5 | 556.3 / 574.9 / 250.1 |
| Ghost group split 1.5 Ma, 10% at 100 ka | 37.32 | 34.3 | 12 | 12 / 0 / 0 / 1 | 1 | 0 | 44.8 | 3.7 | 772.8 / 884.8 / 182.9 |
| Ghost group split 3 Ma, 3% at 300 ka | 44.36 | 37.54 | 89 | 93 / 16 / 0 / 2 | 2 | 1 | 332.3 | 7.5 | 474.1 / 630.9 / 354.7 |
| Ghost group split 5 Ma, 1% at 500 ka | 51.71 | 44.8 | 131 | 137 / 21 / 11 / 6 | 6 | 1 | 489.1 | 22.4 | 253.9 / 250.1 / 153.1 |

**Real catalog, for comparison:**
- Deep verified stretches: 34 Denisovan-only, 20 Neanderthal-only, 134 "neither", 15 matched to both archaics.
- Of these, the ones at least as divergent as block D (≥34.15 per 10 kb): 12 Denisovan-only, 4 Neanderthal-only, 70 neither, 7 both.
- Of those, the ones also at 10–15% frequency: 8 Denisovan-only, 1 Neanderthal-only, 29 neither, 5 both.

**Reading:**
- **Plain shared ancestry and the Ragsdale 2023 models never reach block D's divergence.** Their maxima are 31.1 and 22–28 differences per 10 kb. The rerun baseline maximum of 31.1 is a little higher than the earlier 29.4 because of different random seeds, but it is still below 34.15.
- **The Cousins 2025 model reaches it once:** one Africa-only stretch at 34.34. It matched both archaics, not Denisovan specifically, and its frequency was 5.6%.
- **The ghost-group models do produce stretches as divergent as block D,** and more of them the older the split: 14, 12, 89 and 131 stretches for the 2, 1.5, 3 and 5 Ma splits.
- **But almost all of those match both archaics** (or neither), not Denisovan specifically. A group that split from the human line before humans split from Neanderthals and Denisovans is equally distant from both.
- Denisovan-type hits at block D's divergence are rare: 2, 1, 2 and 6 windows. Only 1 each in the 3 Ma and 5 Ma models is also at 10–15% frequency.
- **The ghost models also overproduce deep stretches overall.** They predict about 2,000–9,000 deep Africa-only stretches per genome, mostly matched to both archaics, and hundreds of deep Denisovan-type or Neanderthal-type stretches. The real catalog has 34, 20 and 134.
- So a long-separated ghost group can explain block D's **divergence**, but not its **Denisovan-specific match**, and not the genome-wide counts, at least in these simple forms.

## Part 2 — local mutation rate (Ensembl EPO primate alignments)

We measured divergence in block D (hg38 chr10:64,664,651–64,698,911), in its ±100 kb and ±1 Mb flanks, and in 60 of the Stage Z9 genome-wide baseline windows.

| comparison | baseline mean | block D | block D ÷ baseline | flanks ±100 kb ÷ baseline | flanks ±1 Mb ÷ baseline |
|---|---|---|---|---|---|
| human–chimp | 0.01302 | 0.00974 | **0.75** | 0.98 | 0.97 |
| human–gorilla | 0.01682 | 0.01684 | **1.00** | 0.95 | 0.97 |
| chimp–gorilla | 0.01693 | 0.01658 | **0.98** | 0.94 | 1.00 |
| human–orangutan | 0.03341 | 0.03602 | 1.08 | 1.00 | 0.99 |

To close the gap from 29.4 to 34.15, the local mutation rate would need to be about **1.16 times** the baseline. Block D's ape divergence is **not raised**: human–gorilla and chimp–gorilla are at the baseline, and human–chimp is lower (0.75, the same as the catalog's earlier calibration factor of 0.755). **A locally higher mutation rate does not explain block D's divergence.** If anything, the lower human–chimp figure points the other way.

## Which explanation fits best?

Neither fully explains block D.
- **Local mutation rate:** ruled out by the ape alignments.
- **Ragsdale-style weak structure:** does not reach block D's divergence.
- **Cousins-style structure:** reaches it only barely, and not with a Denisovan-specific match.
- **Long-separated ghost groups:** produce stretches as divergent as block D, but these mostly match both archaics. The models also predict far more deep stretches than the catalog contains.

Of the explanations tested, a long-separated ghost group comes closest on divergence alone. It still fails on the Denisovan match and on the genome-wide counts. Block D's combination of high divergence, a Denisovan-specific match and restriction to Africa remains unexplained by these models.

## Caveats
- Only 750 Mb was simulated per model, so counts of rare hits (0–6) are uncertain.
- The Cousins size histories were read off a figure.
- The ghost models are simple pulse models.
- The earlier 29.4 maximum came from a run with different seeds.

## Sources (open data)
- Ragsdale AP, Weaver TD, Atkinson EG, Hoal EG, Möller M, Henn BM, Gravel S. A weakly structured stem for human origins in Africa. Nature 617:755–763 (2023). Demes models from the Supplementary Data.
- Cousins T, Scally A, Durbin R. A structured coalescent model reveals deep ancestral structure shared by all modern humans. Nature Genetics 57:856–864 (2025).
- Ensembl EPO primate alignments, via the Ensembl REST API.
- Stage Z9 genome-wide baseline windows.
- 1000 Genomes Project Consortium, Nature 2015 (sample sizes).
- msprime: Baumdicker et al. 2022. Demes: Gower et al. 2022.

## Downloads

New downloads for this stage: about **66 MB** (49.7 MB of Ensembl EPO slices logged in `bytes_followup2.log`, plus about 16 MB of paper PDFs, supplementary files and GitHub/Zenodo listings). That is well under the 2 GB cap. Scratch was deleted afterwards.
