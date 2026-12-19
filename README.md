# West African Ghost DNA and the Denisovan Match: open-data tests of untested hypotheses

**Author:** R. Taylor (Independent Researcher)

The name refers to the one Denisovan-matching stretch of DNA we tested on chromosome 10. It does **not** claim that Denisovans mixed into Africans.

> **Everything in this repository is an untested hypothesis.** This is independent, exploratory work using only free, public, openly licensed data and free computing. None of it has been peer reviewed. Treat every result as a lead to check, not a finding.

## Repository layout

| Folder | Contents |
|---|---|
| [`scripts/`](scripts/) | Analysis scripts for the 18 Dec 2026 rooted-tree / local-clock check, the Cousins et al. 2025 full gene-conversion simulation (Run 1), and the skeptic checks, plus an index of every earlier script |
| [`results/`](results/) | Compact summary tables and figures: [`trees/`](results/trees/), [`skeptic_checks/`](results/skeptic_checks/), [`simulations/`](results/simulations/), [`catalog/`](results/catalog/), [`baseline_audit/`](results/baseline_audit/), [`trace_overlap/`](results/trace_overlap/), [`ape_check/`](results/ape_check/), [`denisovan_origin/`](results/denisovan_origin/) |
| [`manuscript/`](manuscript/) | Current paper draft (v4.3, 19 Dec 2026) as PDF and Markdown, with the Zenodo and OSF description texts (prepared only; nothing has been submitted) |
| [`stages/`](stages/) | All earlier verified stage folders, kept together in their original layout so that each stage's scripts, results and write-ups stay side by side (stage links inside them still work) |
| [`references.md`](references.md) | Paper notes on the core archaic-ancestry papers |

The earlier stage folders were moved under `stages/` unchanged. Scripts use absolute paths from the original working computer (`/workspace/ghost-dna/...`), so moving them inside the repository does not change how they ran.

## What this project asks

Scientists have found signs that some West African people carry a small share of DNA from an old "ghost population", a group of ancient human cousins known only from their DNA, with no bones yet tied to them (Durvasula & Sankararaman 2020). A 2026 study (Zhang et al., TRACE) mapped ghost stretches in many groups of people. We used open data to test three ideas:

1. **Subtract and see what's left.** Remove the ghost stretches that TRACE says all humans share, then re-run the West African test on what remains.
2. **An ancient-DNA clock.** Check when West-Africa-only ancient markers show up in genomes of people who lived long ago.
3. **The X chromosome and sperm-making genes.** Compare where shared and West-Africa-only ghost stretches sit.

Along the way, one stretch of DNA on chromosome 10 stood out, and most of the later work focused on it. Later we built a genome-wide catalog of 203 deep, Africa-only stretches that match archaic genomes, including 34 that look Denisovan-like ("Denisovan-looking DNA").

## Summary of verified results to date (all untested hypotheses)

| Topic | Result | Where |
|---|---|---|
| chr10 block D | 34.3-kb stretch (hg19 chr10:66,424,408-66,458,668) carried by about 13% of African copies of chromosome 10; closest match is the Altai Denisovan, while the Vindija, Altai and Chagyrskaya Neanderthals carry the ordinary version; confirmed real by 30x read checks; already carried (two copies) by the ~1,900-year-old Ballito Bay individual; intergenic | [stages/followup/README_stageT_chr10_locus.md](stages/followup/README_stageT_chr10_locus.md), [stage X](stages/followup/README_stageX_30x_depth.md), [stage Z1](stages/followup/README_stageZ1_ancient_africa.md) |
| Genome-wide count | About 0-25 Africa-only Denisovan-looking stretches genome-wide, close to what chance alone predicts (about 5-30) and below the 200-800 expected from 1% mixing with an unknown cousin group; consistent with block D being an ancient leftover | [stage Z5](stages/followup/README_stageZ5_genomewide_count.md) |
| Genome-wide catalog | 203 deep Africa-only archaic-matching stretches: 34 Denisovan-looking, 20 Neanderthal-looking, 15 both, 134 neither; block D ranks #4 | [results/catalog/](results/catalog/), [stages/catalog/README.md](stages/catalog/README.md) |
| Part 6 (18 Dec) | Block D about 3.4 Ma (gorilla-calibrated 3.41 Ma); below-average but not a true recombination coldspot; with realistic gene conversion the Ragsdale 2023 merger model's extreme Denisovan-looking stretches drop from 10.7 to 0.2 per genome; origin of block D unresolved | [stages/catalog/followup5/README.md](stages/catalog/followup5/README.md) |
| TRACE Zenodo overlap | Only 1 of 34 Denisovan-looking stretches (3 of 203) overlaps the ghost stretches TRACE finds in all six groups | [results/trace_overlap/](results/trace_overlap/), [stages/trace-zenodo/README.md](stages/trace-zenodo/README.md) |
| Great-ape check of the 34 | Median ape-calibrated age 2.76 Ma; 14 of 34 are 3 Ma or older; none looks like a leftover from before the human-ape split | [results/ape_check/](results/ape_check/) |
| Dense real baseline and audit | 13,028 real 34-kb windows on chr19-22 (4,145 clean scored; median 15.14, 99th percentile 35.91 differences per 10 kb); the earlier 9-20x gap in moderately old stretches mostly came from a filter mismatch; stitching errors only lower scores | [results/baseline_audit/](results/baseline_audit/), [stages/catalog/followup6/README.md](stages/catalog/followup6/README.md) |
| Four Denisovan-origin checks | 721 shared new letters vs 759 shared old ape-like letters; median split between the African deep copy and the Altai Denisovan copy 1.25 Ma; deep copy fully present in 0 of 34 stretches in the three Neanderthals; Ballito Bay carries it at 6 of 34; 7 of 34 also seen in Oceanians | [results/denisovan_origin/](results/denisovan_origin/) |
| **Simulation Run 1 (18 Dec): sharp drop** | Cousins et al. 2025 model (1.5 Ma split) with **full gene conversion** (5.9e-8 per bp, 100 bp tracts) on the pyrho YRI map, 600 replicates, 3 Gb. Extreme stretches (score >= 34.15) per genome fell **81%**, from **375.6** without gene conversion to **71.5**, against **530.7** in the real African baseline on the same scoring. Extreme Denisovan-looking stretches fell from **11.3** to **0.0** per genome. So this model with full gene conversion does not reproduce the real extreme Denisovan-looking stretches. | [results/simulations/run1_cousins_fullGC_summary.json](results/simulations/run1_cousins_fullGC_summary.json) |
| Simulation Runs 2 and 3 | Ragsdale 2023 merger with half gene conversion (3.0e-8) and quarter gene conversion (1.5e-8), pyrho YRI map: ultra-deep Denisovan-looking stretches per genome 0.67 and 4.18 (from 10.74 with no gene conversion; 0.22 at full) | [results/simulations/README.md](results/simulations/README.md) |
| Rooted trees and local clock (8 stretches) | At **chr13:105,866,000**, which sits on a DNA-shuffling hot spot (pyrho YRI 98th percentile), the African deep copy differs from the Altai Denisovan at only 3 of 16,873 letters and from Ballito Bay at 0; the rooted tree groups the African deep copy, Ballito Bay, the Altai Denisovan and the Papuan deep copy together with **100%** bootstrap support. Block D: same deep grouping at 96.5%, split about 1.83 Ma. Other stretches vary (for example chr6:94,378,000 gives only 4.5% support). Trees are descriptive, not a formal test. | [results/trees/](results/trees/) |
| Skeptic checks of the 34 | **0/34** overlap 1000 Genomes phase 3 inversions (2 more within 50 kb); **0/34** overlap UCSC segmental duplications (4 more within 50 kb); **0/34** in the HLA region; **20/34** intergenic (11 coding exon, 2 non-coding exon, 1 intronic); **0/34** overlap TRACE super-archaic calls, but those calls cover only ~1.8 Mb, so this is **inconclusive**; 4 of the 7 Papuan-shared stretches overlap TRACE ordinary Oceanian Denisovan calls (1.38 expected, p = 0.022). The Hubisz et al. 2020 full super-archaic tracks could not be retrieved. | [results/skeptic_checks/](results/skeptic_checks/) |

Plain reading: the results so far lean toward the 34 Denisovan-looking stretches being very old leftovers shared by some Africans and Denisovans, but where they came from is still unresolved.

### More 18 Dec 2026 checks (untested hypotheses)

| Topic | Result | Where |
|---|---|---|
| Body traits and tract lengths of the 34 | One benign canonical missense shared with the Altai Denisovan (`MS4A8` Val95Leu); `SLC9A9` (`chr3:143.41 Mb`) height GWAS link; GTEx eQTLs at diagnostic SNPs in 19/34. Unbroken lengths 16.7-139.3 kb (median 59.8 kb), median pyrho YRI length-based age ~127 ka; one peak fits better than two | [results/traits_and_two_waves/](results/traits_and_two_waves/) |
| Ancient African skeletons at the 34 | Ballito Bay A (~2,000 BP): 2 two-copy + 5 partial; Mota (~4,500 BP): 3 partial; Shum Laka I10872 (~7,800 BP): 2 two-copy + 5 partial; `chr3:143.41 Mb` and `chr8:13.68 Mb` in all three; Taforalt not scoreable cleanly | [results/ancient_africa_34/](results/ancient_africa_34/) |
| X chromosome, sperm genes, gene deserts | No X-chromosome or sperm/testis-gene blank spot (chrX: 7 clean deep stretches at the autosomal threshold, p = 0.33/0.90; 16 at the mutation-rate-adjusted threshold, including Denisovan-looking `chrX:4.40-4.434 Mb`). Protein-coding genes depleted in the 34 (0.62x, p = 0.015) and the 134 mystery stretches (0.73x, p = 0.002), not in Neanderthal-only or both-archaic stretches | [results/x_sperm_depletion/](results/x_sperm_depletion/) |
| 134 mystery stretches | Same median length (60.3 vs 59.8 kb, p = 0.85) and length-based age (~116 vs ~127 ka, p = 0.89) as the 34; one wave fits the pooled 168; same pan-African footprint; somewhat deeper split (3.40 vs 2.95 Ma, p = 0.038). Ape check of the 7 deepest: 0/6 checkable are ape leftovers, 0/7 duplicated, 1 unresolved; only `chr19:50.49 Mb` stays at 6.11 Ma after gorilla/orangutan calibration | [results/mystery_134/](results/mystery_134/) |
| Gene-conversion showdown and tuned ghost | Full gene conversion = initiation rate 5.9e-8/bp/gen with 100 bp tracts (~5.9e-6/bp/gen per-site involvement). Split-and-merger models lose 98-100% of ultra-deep Denisovan-looking stretches; a 2.75 Ma ghost (5% at 127 ka) drops only 14% (104.5 to 89.9). Tuned ghost (1.5% at 250 ka): 12.36 +/- 6.91 at 100 bp vs real 12; 4.96 +/- 4.96 at 300 bp. Caveats: simulated tracts ~2.3-2.5x longer than real 59.8 kb; counts rest on 1-3 simulated stretches | [results/path1_gc_showdown/](results/path1_gc_showdown/) |
| Path 1 stretch-length test (v3.5) | Moving the ghost pulse into Africans earlier (350 ka at 1.5% and 3%; 450 ka at 1.5%, 3% and 5%; 550 ka at 1.5%; 36 paired 5-Mb segments each, full gene conversion) shortens all-types median unbroken lengths only partway (76.4-177.2 kb; mostly ~76-118 kb; versus 125.2-139.0 kb at 250 ka and ~60 kb in the real catalog). Ultra-deep Denisovan-looking stretches fall to 0 at 350 ka/1.5% and in every 450-550 ka run; 350 ka/3% gives 13.56 ± 13.56 from one tract. The ~2x length gap stays an open challenge for single-pulse ghost models | [results/path1_length_test/](results/path1_length_test/) |

| Long-read lengths and regional spread (v3.6) | HPRC Release 2 long-read lengths of the 34 Denisovan-looking stretches, paired in the same 222 people, are essentially unchanged from short-read lengths (64.6 vs 70.3 kb; median ratio 1.00; 18/34 identical, 0 shorter). The 8 stretches at 10-15% African frequency are at >= 5% in all five 1000G African populations and in at least one African hunter-gatherer group | [results/longread_and_freq_check/](results/longread_and_freq_check/) |
| Path 1 recombination-rate check (v3.6) | Fixing recombination at the real 0.411 cM/Mb at 250 ka: 1.5% gives 13.20 +/- 7.58 ultra-deep Denisovan-looking stretches (real 12) and 4.12 +/- 4.12 in the 10-15% band, with median lengths 120.7 kb (Denisovan-looking) and 114.8 kb (all types), ~17-21% shorter than the variable-map baseline; 3% gives 9.26 +/- 6.59 in the 10-15% band but 32.57 +/- 12.11 Denisovan-looking. Simulated stretches stay ~1.7-2.0x longer than the real ~60 kb | [results/path1_recomb_check/](results/path1_recomb_check/) |
| Flanking maps and gene conversion (v4.0) | Real pyrho map at the 34 stretches plus gene conversion (2e-8, 300 bp): caller-measured all-types medians 123.8 kb (1.5%) and 106.9 kb (3.0%), 1.76x / 1.52x the long-read median of all 34 (70.3 kb); true spans 101.6 / 90.5 kb. The length gap is not closed | [results/path1_gc_hotspot_check/](results/path1_gc_hotspot_check/) |
| 34:20 split controls (v4.0) | No callable-site imbalance (931 of 1,469 sites for Altai Denisovan, Vindija and Altai Neanderthal); 34:20, 34:19 and 33:21 in matched comparisons (p = 0.053-0.134); second-stage outside-Africa cutoff leaves counts unchanged; first-stage filter relaxation not yet scored | [results/ratio_34_20_check/](results/ratio_34_20_check/) |

## Manuscript

[manuscript/paper.pdf](manuscript/paper.pdf) and [manuscript/paper.md](manuscript/paper.md) are the current draft (v4.3, 19 Dec 2026; v4.3 is a wording correction of v4.2 after the three-judge public-publish vote on v4.2, with no findings changed), which adds the v4.0 flanking-map/gene-conversion length check and the 34:20 split controls (Sections 3.18-3.19, Figures 20-21) to v3.9, and builds on v3.9, adding the 18 Dec 2026 findings: body-trait links and tract lengths of the 34, ancient African skeletons, X-chromosome/sperm-gene/gene-desert tests, the 134 mystery stretches and ape check, gene-conversion Runs 2-3, and the ghost-model gene-conversion showdown and tuned confirmation. Rebuild with `scripts/paper/`. See [manuscript/README.md](manuscript/README.md).

## Figures

Curated figures are organized into [stages/figures/main/](stages/figures/main/) and [stages/figures/supporting/](stages/figures/supporting/). See [stages/CHARTS.md](stages/CHARTS.md) for the full list and rationale for every chart. New 18 Dec figures: [results/trees/top_hits_family_trees.png](results/trees/top_hits_family_trees.png) and [results/skeptic_checks/superarchaic_skeptic_checks.png](results/skeptic_checks/superarchaic_skeptic_checks.png).

*Note: the earlier chart selection was made with an AI reviewer (Google Gemini, `gemini-4-neon`) and checked by the project.*

## Stages

| Stage | What it tested (links to the write-up) |
|---|---|
| Step 0 | [How much TRACE's ghost stretches overlap the Durvasula & Sankararaman 2020 West African stretches](stages/overlap/README.md) |
| Checkpoint 2 | [Re-making the main West African pattern from Durvasula & Sankararaman 2020](stages/reproduce/README.md) |
| Checkpoint 3 | [Do computer models with a ghost group make the same pattern?](stages/simulate/README.md) |
| Checkpoint 4 | [Is the West African signal inside the stretches TRACE says all humans share?](stages/checkpoint4/README.md) |
| Hypothesis 1 | [Subtract the shared ghost stretches and see what's left](stages/subtract/README.md) |
| Hypothesis 2 | [Ancient DNA check with Ballito Bay](stages/ancient/README.md) |
| Hypothesis 3 | [Ghost stretches vs sperm-making genes (first pass)](stages/testis/README.md) |
| Lengths | [Are Yoruba-only ghost stretches from a later mixing pulse?](stages/lengths/README.md) |
| High-frequency | [Common, Yoruba-only ghost stretches](stages/highfreq/README.md) |
| Raw check | [Raw-genotype look at windows where the two methods disagree](stages/rawcheck/README.md) |
| Stages A-Z12 | Stage write-ups `stages/followup/README_stage*.md` (A to Z12), including chr10 block D discovery (T), 30x read check (X), ancient Africa (Z1), rooted trees (Z4), genome-wide count (Z5) and long-read assemblies (Z12) |
| Genome-wide catalog | [22-autosome catalog of deep Africa-only archaic-matching stretches](stages/catalog/README.md) |
| Catalog follow-ups | [follow-up](stages/catalog/followup/README.md), [follow-up 2](stages/catalog/followup2/README.md), [follow-up 3](stages/catalog/followup3/README.md), [follow-up 5](stages/catalog/followup5/README.md), [follow-up 6](stages/catalog/followup6/README.md) |
| TRACE Zenodo overlap | [TRACE Zenodo archive vs our 203-stretch catalog](stages/trace-zenodo/README.md) |
| Ape check | [Great-ape check of the 34 Denisovan-looking stretches](stages/catalog/ape_check/README.md) |
| Denisovan-origin checks | [Four checks on where the 34 Denisovan-looking stretches came from](stages/catalog/denisovan_origin/README.md) |
| Rooted trees and skeptic checks | [scripts/README.md](scripts/README.md) (18 Dec 2026) |

Running log: [stages/autopilot/PROGRESS.md](stages/autopilot/PROGRESS.md). Paper notes: [references.md](references.md).

## AI-generated literature notes (need checking)

The folders [stages/neon-review/](stages/neon-review/) and [stages/ai-studio/](stages/ai-studio/), plus the `*gemini*` files in [stages/followup/stageE2/](stages/followup/stageE2/), hold **AI-generated literature notes and brainstorming** from a Google AI Studio model. AI models can invent or garble papers. **These notes still need checking against the original sources** and are not results. Only public science was sent to the model.

## Data sources (all open)

| Source | What we used | Citation | Terms / license |
|---|---|---|---|
| 1000 Genomes Project, phase 3 and NYGC 30x | Modern genomes (Yoruba, Esan, Gambian, Mende, Luhya and others); phase 3 structural-variant map (inversions) | 1000 Genomes Project Consortium 2015, *Nature* 526:68; Sudmant et al. 2015, *Nature* 526:75; Byrska-Bishop et al. 2022, *Cell* 185:3426 | Open access (IGSR / Fort Lauderdale terms) |
| HGDP whole genomes | 54 worldwide groups, incl. Mbuti, San, Biaka, Mandenka, Yoruba, Middle East, Oceania | Bergström et al. 2020, *Science* 367:eaay5012 | "Freely available with no restrictions" (Sanger data-access README) |
| Altai Denisovan | High-coverage archaic genome | Meyer et al. 2012, *Science* 338:222 | MPI-EVA public release (Fort Lauderdale terms) |
| Vindija, Altai and Chagyrskaya Neanderthals | High-coverage archaic genomes | Prüfer et al. 2014, *Nature* 505:43; Prüfer et al. 2017, *Science* 358:655; Mafessoni et al. 2020, *PNAS* 117:15132 | MPI-EVA public release (Fort Lauderdale terms) |
| TRACE archaic-stretch calls | Ghost, Denisovan and super-archaic segments in 1000 Genomes groups | Zhang et al. 2026, *Science* 393:eaef8874, doi:10.1126/science.aef8874 (corrected 11 Sep 2026); data doi:10.5281/zenodo.19685110 | CC-BY-4.0 (data) |
| West African archaic maps (ArchIE) | Yoruba and Mende ghost-stretch maps | Durvasula & Sankararaman 2020, *Sci. Adv.* 6:eaax5097, doi:10.1126/sciadv.aax5097 | Article CC BY-NC 4.0; maps from the authors' public release |
| Ancient Africans: Ballito Bay reads | Ancient-DNA check of block D and the 34 stretches | Schlebusch et al. 2017, *Science* 358:652, doi:10.1126/science.aao6266 (ENA PRJEB22660) | Public archive (ENA) |
| Ancient Africans: Allen Ancient DNA Resource (Shum Laka, Mota and others) | Genotype checks | Mallick et al. AADR v66, doi:10.7910/DVN/FFIDCW; Lipson et al. 2020; Lipson et al. 2022; Gallego Llorente et al. 2015 | CC0 |
| Deep-structure model | Cousins et al. 2025 split-and-merger simulations | Cousins, Scally & Durbin 2025, *Nat. Genet.* 57:856, doi:10.1038/s41588-025-02117-1 | CC BY 4.0 |
| Weakly structured stem model | Ragsdale et al. 2023 simulations | Ragsdale et al. 2023, *Nature* 617:755 | Open access |
| Recombination maps | deCODE 2019 and pyrho YRI | Halldorsson et al. 2019, *Science* 363:eaau1043; Spence & Song 2019, *Sci. Adv.* 5:eaaw9206 | Public |
| Super-archaic gene flow | Partial super-archaic lists (S1, S2 Tables) | Hubisz, Williams & Siepel 2020, *PLOS Genet.* 16:e1008895 | CC BY 4.0 |
| UCSC Genome Browser tracks, GTEx | Reference genome, RefSeq genes, segmental duplications, annotations | Kent et al. 2002; GTEx Consortium 2020, *Science* 369:1318 | Free public use |

Each stage write-up lists the exact files, versions and links it used. If a citation here differs from a stage write-up, the stage write-up is the more detailed record.

## How to reproduce

1. **Get the repository:** `git clone https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna.git`.
2. **Install dependencies:** Linux with Python 3.10+; `pip install numpy scipy pandas matplotlib pillow cyvcf2 pysam msprime tskit pyBigWig pyliftover`. Some stages also use `bcftools`, `tabix` and `samtools`.
3. **Raw data is not stored here** (genomes are many gigabytes, and no VCF, BAM or CRAM files are included). Each stage README names the public files it streamed or downloaded and the regions it pulled. Most scripts stream just the regions they need from the public servers listed above.
4. **Earlier stages:** follow the stage table above in order. Each folder under `stages/` holds its own `.py` scripts and writes the small results (`.json`, `.tsv`) and plots kept next to them.
5. **Rooted trees and local clock (8 stretches):** `scripts/build_seqs.py` builds the per-stretch sequences, then `scripts/run_gd66.py`, `scripts/outputs_gd66.py` (writes `local_clock_and_trees_8loci.tsv`), `scripts/plot_gd66.py` (writes `top_hits_family_trees.png`) and `scripts/write_summary.py` (writes `summary_trees_and_clock.json`). These read earlier outputs in `stages/catalog/denisovan_origin/` and `stages/catalog/ape_check/`.
6. **Simulation Run 1 (Cousins et al. 2025 + full gene conversion):** `bash scripts/run_all.sh` runs `scripts/rescore_gc.py` for Runs 1-3 in turn (long; single thread); `scripts/summarize_run1_readonly.py` writes `run1_cousins_fullGC_summary.json` from the large per-replicate output (not stored here).
7. **Skeptic checks:** `scripts/analyze_superarchaic_checks.py` writes the TSV and JSON in `results/skeptic_checks/`; `scripts/plot_superarchaic_checks.py` draws the figure. Reference tables (UCSC, 1000 Genomes SV map, Hubisz 2020 tables) are downloaded by the analysis and not stored here.
8. **Paths:** scripts use file paths from the original computer (`/workspace/ghost-dna/...`). Change these to your own folders.
9. A few scripts call the Google AI Studio API. They read the key from the `GEMINI_API_KEY` environment variable. No key is stored here.

## Licenses

- **Code** (`.py` and `.sh` files): MIT License, see [LICENSE](LICENSE) (same text in [LICENSE-CODE](LICENSE-CODE)).
- **Text, figures, tables and the manuscript**: Creative Commons Attribution 4.0 International (CC-BY-4.0), see [LICENSE-TEXT](LICENSE-TEXT) (same text in [LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)).
- Third-party data and papers keep their own licenses (see the table above). Small metadata files copied from public datasets keep their original terms.

## How to cite

See [CITATION.cff](CITATION.cff). Plain form: R. Taylor (Independent Researcher), *West African Ghost DNA and the Denisovan Match: open-data tests of untested hypotheses*, 2026. https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna


### Long-Read Pangenome (HPRC/HGSVC3), Tract Length & ABBA-BABA (18 Dec 2026)

Results and scripts in `results/hprc_abbababa/` and `scripts/` (untested hypothesis):

- **Long-read inversion check (HPRC Release 2, 232 samples incl. 70 AFR; HGSVC3, 65 samples):** **0/34** Denisovan-looking stretches overlap any long-read inversion or reversed-orientation complex variant (nearest inversion 7.8 Mb from `chr13:105,866,000`, 6.4 Mb from `chr10` Block D).
- **Exact unbroken length (`E[L] = 1/(r*t)`):** `chr13:105,866,000` spans **16.7 kb** (`0.0139 cM` deCODE / `0.0192 cM` pyrho) on a fast shuffling hotspot (~151k–208k yr expected length age), whereas `chr10` Block D spans **44.7 kb** (`0.00335 cM` deCODE / `0.00779 cM` pyrho) in a slow shuffling region (~372k–865k yr expected length age).
- **Formal ABBA-BABA (`D`-statistics, Chimp outgroup; holds on transversions/non-CpG):**
  - `D(Ordinary AFR, Deep AFR, Altai Denisovan, Chimp)` = **-0.864** (`z = -22.1`) across all 34 (`-1.0` at `chr13` and Block D).
  - `D(Ordinary AFR, Ballito Bay, Altai Denisovan, Chimp)` = **-0.677** (`z = -6.5`; `-0.818` transversion-only) across the 6 stretches carried by Ballito Bay (`-1.0` at `chr13`, `-0.99` at Block D).
  - `D(Vindija Neanderthal, Altai Denisovan, Deep AFR, Chimp)` = **-0.672** (`z = -9.2`) across all 34 (`-1.0`, 0 vs 17 at `chr13`; `-0.27`, `p = 0.31` at Block D alone).
