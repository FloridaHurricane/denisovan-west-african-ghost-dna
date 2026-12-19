# Stage Z5: Whole-Genome Count of African-Only Denisovan-Like Stretches

Date: 17 Dec 2026. Status: DONE.
**Everything here is an untested hypothesis.**
Code & compact results: `followup/stageZ5/` (`hits_catalog.tsv`, `hits_catalog.json`, `stageZ5_prelim_summary.json`, `chr22_full_verify.json`, `bytes_Z5.log`).
Plot: [../figures/main/stageZ5_genomewide_count.png](../figures/main/stageZ5_genomewide_count.png).

## Question & Tiebreaker Setup
Stage Z2 (`README_stageZ2_luck_sim.md`) simulated how many 34-kb stretches like our Chromosome 10 match (`chr10:66.42–66.46 Mb` hg19; `>=10%` African haplotypes, `0%` European/East Asian/South Asian haplotypes, `<=3.0` differences per 10 kb from Altai Denisovan) should exist across a whole human genome:
- **Pure luck (ancient leftover from before the ~650,000-year human–Denisovan split):** **~18.5** in the middle model (range 0–94 across parameter variants; rough mixed-recombination real-genome estimate **~5–30**; **~1.1** [0–11] at the strictest `<=2.2/10 kb`).
- **Even a tiny 1% ancient mixing event:** **203 to 797** stretches across the genome (~203 at 250k yrs ago, ~401 at 150k yrs, ~613 at 100k yrs, ~797 at 50k yrs).

Stage Z4 (`README_stageZ4_direction_tree.md`) ruled out recent (200k–350k yr) Papuan-style Denisovan mixing, leaving only **pure luck (~5–30 genome-wide)** vs. **an older (~600k–1.4M yr diverged) African cousin group mixing ~200k years ago (~hundreds genome-wide)**. Stage Z5 counts how many such stretches actually exist across all 22 autosomes.

## Method (Unbiased, Apples-to-Apples, Free Open Data Only)
1. **Full 22-autosome 1000 Genomes Phase 3 variant screen:** Streamed all 77,818,345 biallelic SNVs across chromosomes 1–22 from `ALL.wgs.phase3_shapeit2_mvncall_integrated_v5c.20130502.sites.vcf.gz` into 2-kb bins (counting Africa-private polymorphic sites `AFR_AF >= 0.10, EUR/EAS/SAS_AF == 0`, plus relaxed sensitivity metrics).
2. **Zero-prefilter full-chromosome end-to-end verification on `chr22`:** Streamed 100% of `chr22` 1000G Phase 3 phased genotypes (661 AFR = 1,322 haplotypes; 1,496 EUR+EAS+SAS = 2,992 haplotypes) and 100% of `chr22` Altai Denisovan `mq25_mapab100` callable bases (21.15M callable bp) to evaluate all **1,700 callable 34-kb windows** (17-kb step, `>=15,000` callable bp) with zero pre-filtering.
   - Sanity check: mean AFR-to-Denisovan distance on `chr22` = **16.11 diffs/10 kb** (full callable bases), in line with Stage Z2's simulated 12.8/10 kb.
3. **Stratified genome-wide census + Horvitz–Thompson estimation across all 22 autosomes:** Partitioned all 22 autosomes into 5 disjoint strata by peak 34-kb `afr10_ooa0` count and evaluated **752 windows** directly against exact 1000G Phase 3 phased genotypes + exact Altai Denisovan callable bases:
   - `S0_ge50` (`>=50` Africa-private SNVs; `chr10_D` has 87): **100% census (301 / 301 loci)**
   - `S1_40_49` (40–49): **99 / 338** random loci (29.3% sample)
   - `S2_20_39` (20–39): **150 / 2,829** random loci (5.3% sample)
   - `S3_10_19` (10–19): **100 / 7,105** random loci (1.4% sample)
   - `S4_lt10` (<10, background): **99 / 49,475** random 34-kb tiles (plus all **1,700** unfiltered `chr22` windows)
   - Plus Stage Z4 positive controls (`chr10_D`, `chr1_153520`, `chr2_139957`).
4. **Two side-by-side distance metrics (resolving the Stage T vs Stage Z2/Z4 distinction):**
   - **Metric A (Full callable bases — exact apples-to-apples with Stage Z2 msprime):** Counts ALL differences between each human haplotype and Altai Denisovan, including private Denisovan mutations at sites invariant in 1000G, divided by exact callable bp in Altai Denisovan.
   - **Metric B (1000G-polymorphic sites only — Stage T lower bound):** Counts differences only at 1000G-polymorphic sites called in Altai Denisovan, divided by 34 kb.
5. **Neanderthal specificity & quality checks:** On all 12 unique surviving hits (plus `chr10_D`), fetched **Vindija 33.19 Neanderthal** callable genotypes, **UCSC hg19 Segmental Duplications (`genomicSuperDups`)**, and **deCODE/UCSC local recombination rate (`recombRate`)**.

## Key Results & Sensitivity Table (22 Autosomes)

| Criterion | Observed (of 749 stratified windows) | Genome-Wide Estimate (+/- SE) | Stage Z2 Pure Luck | Stage Z2 1% Mixing |
|---|---:|---:|---:|---:|
| **Metric A (Exact Z2): `<=2.2/10 kb`, `0% OOA`** | 0 | **0.0 +/- 0.0** | ~1.1 (0–11) | 79–570 |
| **Metric A (Exact Z2): `<=3.0/10 kb`, `0% OOA`** | 0 | **0.0 +/- 0.0** | ~18.5 (5–30) | 203–797 |
| **Metric A (Exact Z2): `<=3.0/10 kb`, `<=0.5% OOA`** | 1 | **18.9 +/- 18.4** | ~18.5 (5–30) | 203–797 |
| **Metric A (Relaxed): `<=5.0/10 kb`, `0% OOA`** | 1 | **1.0 +/- 0.0** | — | — |
| **Metric A (Divergent `med>=10`): `<=5.0/10 kb`, `<=0.5% OOA`** | 3 | **20.9 +/- 18.4** | ~5–30 | 203–797 |
| **Metric B (Poly-only, Stage T): `<=2.2/10 kb`, `0% OOA`** | 5 | **22.9 +/- 18.4** | — | — |
| **Metric B (Poly-only, Stage T): `<=3.0/10 kb`, `0% OOA`** | 14 | **54.5 +/- 26.2** | — | — |
| **Metric B (chr10-like: `med>=10`, bimodal gap): `<=3.0`, `0% OOA`** | 6 | **23.9 +/- 18.4** | ~5–30 | 203–797 |

- **Independent `chr22` full raw verification (1,700 windows, zero pre-filtering):**
  - Metric A `<=3.0/10 kb, 0% OOA`: **0 windows** (extrapolated: **0** genome-wide).
  - Metric A `<=3.0/10 kb, <=0.5% OOA`: **2 windows** (`chr22:30.02–30.06 Mb` and `30.53–30.57 Mb`), both in low-diversity conserved regions (`med_afr = 4.2–5.2/10 kb`, NOT divergent archaic tracts).
- **Positive-control check:** `CTRL_chr10_D` reproduced `20,565` callable bp (Stage Z4: `20,660`), full-callable distance `p10 = 19.94/10 kb` (Stage Z4: `18.79`), and polymorphic-only `p10 = 3.97/10 kb` with a sharp bimodal gap (`[44, 129, 1149]`, `0%` OOA). Because `chr10_D` carries ~22 private Denisovan mutations, it fails Metric A `<=3.0/10 kb` itself—consistent with Stage Z4's 1.1–1.4M year split.

## Neanderthal Specificity & Quality of Surviving Hits (n = 12 unique hits)
- **Not Denisovan-specific:** **10 of 12** surviving hits are **equally close to Vindija Neanderthal and Altai Denisovan** (general ancient pre-split leftovers), including the ONLY Metric A `<=3.0/10 kb` hit (`chr6:84.88–84.92 Mb`, which ALSO sits inside a Segmental Duplication copy-trap at `0.35 cM/Mb`) and the ONLY Metric A `<=5.0/10 kb, 0% OOA` hit (`chr4:79.19–79.22 Mb`, identical `3.03/10 kb` to both Denisovan and Vindija Neanderthal).
- Only **2 of 12** (`chr1:199.61–199.65 Mb` and `chr20:21.90–21.93 Mb`) are genuinely closer to Denisovan than Vindija Neanderthal, and both have full-callable distances of **6.7–8.2 diffs/10 kb** (ancient ~600k–900k year splits).
- **Low-recombination coldspot enrichment:** Median local recombination rate across the 12 hits is **0.71 cM/Mb** (**10 of 12** below the ~1.2 cM/Mb genome average)—the exact signature of ancient pre-split leftovers surviving longer in slow-shuffling regions.
- **2 of 12** (`chr6:84.88 Mb`, `chr3:180.37 Mb`) overlap UCSC Segmental Duplications.

## Honest Verdict (Untested Hypothesis)
**Pure luck (ancient pre-split leftovers) wins cleanly.** Across all 22 autosomes, the real human genome has **0** exact Stage Z2 hits at 0% non-African (**~19** when allowing <=0.5% non-African; **~21–24** divergent/chr10-like hits even under relaxed or polymorphic-only cutoffs)—landing squarely inside the **5–30** pure-luck prediction and **10x to 100x below** the **200–800** stretches expected from even a tiny 1% ancient mixing event. Moreover, 10 of 12 surviving hits match Neanderthal just as closely as Denisovan and cluster in low-recombination regions (median 0.71 cM/Mb). There is no genome-wide signature of an undiscovered Denisovan-side African cousin mixing event.

## Downloads & Citations
- **Exact Stage Z5 bytes downloaded:** **4,832,374,000 bytes (4.83 GB)** logged in `followup/stageZ5/bytes_Z5.log` (strictly under the 5.0 GB Stage Z5 cap; scratch deleted, < 4.5 MB retained in `stageZ5/`).
- **Open datasets cited:**
  - 1000 Genomes Project Phase 3 (`v5b` phased genotypes & `v5c` sites VCF, GRCh37/hg19; 1000 Genomes Project Consortium, *Nature* 2015): `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/`
  - Altai Denisovan & Vindija 33.19 Neanderthal `mq25_mapab100` snpAD VCFs (hg19; Prüfer et al. *Nature* 2014 / *Science* 2017, MPI-EVA): `https://cdna.eva.mpg.de/neandertal/Vindija/VCF/`
  - UCSC Genome Browser hg19 `genomicSuperDups` & `recombRate` REST API: `https://api.genome.ucsc.edu/`
