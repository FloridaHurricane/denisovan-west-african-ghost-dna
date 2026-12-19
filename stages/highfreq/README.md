# High-frequency, Yoruba-specific ghost segments (TRACE) — UNTESTED HYPOTHESIS
Project notes, 2026-12-16 (ET). Exploratory only. Nothing here is a finding of adaptive introgression. High frequency alone is weak evidence of selection.

**Hypothesis being explored:** some West-Africa-specific ghost archaic segments rose to unusually high frequency in Yoruba (YRI), which *could* hint at adaptive introgression.

## Data and sources (all cited)
- **TRACE ghost segments:** Zhang, Biddanda, Johnson, O'Dushlaine & Moorjani 2026, *Science* 393:eaef8874 (doi:10.1126/science.aef8874; preprint doi:10.64898/2026.03.03.709416). Data: Zenodo doi:10.5281/zenodo.19685110, CC-BY-4.0. Filtered per-haplotype tables in ../overlap/trace_filtered/ (YRI 216 haplotypes, LWK 198, EUR 182, EAS 206, SAS 204, Oceania 184). hg38, autosomes only (no chrX in the release). TRACE recall is about 50%, and segments are filtered to >50 kb and >0.05 cM.
- **Genes:** Human Protein Atlas v26.0 (proteinatlas.tsv.zip, md5 2f76a5a567cff6971f58ea5d6b0f9980, 7.2 MB), CC BY 4.0, https://www.proteinatlas.org/about/licence. Uhlén et al. 2015, *Science* 347:1260419. 20,162 protein-coding genes; categories are HPA "Protein class" and the UniProt keyword-based "Biological process" column.
- **Recombination map:** Beagle PLINK GRCh38 map (https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/), lifted from Auton's HapMap-II map (International HapMap Consortium 2007, *Nature* 449:851). Public and free, but with no named licence.
- **Gene functions:** UniProtKB/Swiss-Prot entries fetched live 2026-12-16 (CC BY 4.0). Links are in the table below.
- **Comparison paper:** Durvasula & Sankararaman 2020, *Sci. Adv.* 6:eaax5097 (doi:10.1126/sciadv.aax5097), Table 1 and the text (read on PMC7015685).
- **Selection source for CD36:** Fry et al. 2009, "Positive selection of a CD36 nonsense variant in sub-Saharan Africa, but no association with severe malaria phenotypes", *Hum. Mol. Genet.* (https://pmc.ncbi.nlm.nih.gov/articles/PMC2701331/).
- **Software:** Python, numpy, pandas, matplotlib, msprime 1.4.5 / tskit 1.0.4 (installed in a scratch venv, deleted after use). No Gemini, AI Studio, or paid model was used.

## Methods
1. **Frequency track:** 1 kb bins (TRACE windows are 1 kb). Frequency in a bin = the share of a population's haplotypes carrying a Ghost-labelled segment there. SINGER exclusion regions were dropped, leaving 2,714.3 Mb callable.
2. **Yoruba-specific bins:** frequency ≤1% in every non-African population (EUR, EAS, SAS, Oceania), i.e. at most 1–2 haplotypes each.
3. **Thresholds:**
   - YRI percentiles over all callable bins: 99th = 9.7%, 99.9th = 22.7%.
   - Over ghost-carrying bins: 99th = 13.0%, 99.9th = 27.3%.
   - Over Yoruba-specific bins: 99th = 6.5%, 99.9th = 13.0%.
   - Fixed cutoffs used: **≥20% (main, close to the genome-wide 99.9th percentile)**, ≥25%, and ≥10% (close to the 99th percentile, broad set). No Yoruba-specific bin reaches 30%; the YRI maximum among Yoruba-specific bins is 28.7%. The genome-wide YRI maximum is 68.5%, but that bin is shared with non-Africans.
4. **Regions:** passing bins within 10 kb of each other were merged.
   - LWK class: "YRI+LWK" if LWK reaches ≥5% in the region, "YRI-only" if LWK stays ≤1%, otherwise "YRI, low LWK".
   - Genes: HPA protein-coding genes overlapping the region or within 50 kb of it.
   - Recombination rate: cM/Mb over the region or a 100 kb window centred on it, whichever is larger. The genome-wide mean on this map is 1.38 cM/Mb.
5. **Nulls:**
   - (a) **Circular shift:** each chromosome's YRI track was shifted by a random offset 1,000 times, with the non-African tracks held fixed. Regions were counted the same way each time.
   - (b) **msprime neutral frequency spectrum:** a toy model with a single ghost pulse into a constant-size YRI population (Ne 10k or 20k) at 44, 125 or 290 kya (29-year generations), 1.3e-8 per bp recombination, and 216 haplotypes. The simulation ran 5×20 Mb per scenario. TRACE's detection was mimicked by keeping only tracts >50 kb and keeping each tract with 50% probability. The pulse fraction was calibrated so detected per-haplotype coverage matched the observed Yoruba-specific coverage (0.53%). The Ne 20k / 290 kya run could not be calibrated (it hit the 50% cap at 37% admixture and still over-produced coverage), so ignore that row.
6. **Gene categories:** tested on the distinct genes within 50 kb of candidate regions. Two permutation schemes were used:
   - (i) Region placement: the same-length regions were dropped at random positions in the callable genome (2,000 permutations for T20, 1,000 for T10). This keeps gene clustering realistic.
   - (ii) Gene-length-decile-matched random control genes (10,000 permutations). This scheme ignores clustering.
   - One-sided enrichment p-values, with Benjamini–Hochberg q across all categories that had ≥2 candidate genes. An immune union set was pre-specified (UniProt Immunity, Innate immunity, Adaptive immunity, Inflammatory response, Antiviral defense, plus HPA Immunoglobulin, T-cell receptor and CD markers).

## Results
### Candidate counts
| threshold (YRI, non-Africans ≤1%) | regions | Mb | YRI+LWK / YRI, low LWK / YRI-only |
|---|---|---|---|
| ≥10% | 192 | 8.04 | 83 / 70 / 39 |
| **≥20%** | **15** | 0.37 | 10 / 0 / 5 |
| ≥25% | 2 | 0.16 | 1 / 0 / 1 |
| ≥30% | 0 | – | – |

### Candidate regions at ≥20% (candidate_regions.csv)
| region (hg38) | length | peak YRI | LWK max | max non-Afr | genes (overlap; within 50 kb) | cM/Mb |
|---|---|---|---|---|---|---|
| chr10:100,143,000-100,300,000 | 157 kb | 28.7% | 0% | 0% | CWF19L1, ERLIN1, PKD2L1, BLOC1S2, CHUK; SCD | 0.32 |
| chr9:1,522,000-1,524,000 | 2 kb | 25.9% | 14.1% | 0% | none | 1.63 |
| chr22:34,579,000-34,591,000 | 12 kb | 24.5% | 5.6% | 0.6% | none | 1.12 |
| chr7:68,907,000-68,963,000 | 56 kb | 24.1% | 14.1% | 1.0% | none | 1.17 |
| chr4:103,510,000-103,552,000 | 42 kb | 23.6% | 18.2% | 0% | –; TACR3 | 1.14 |
| chr8:16,540,000-16,542,000 | 2 kb | 23.2% | 17.7% | 0.6% | MSR1 | 1.82 |
| chr16:79,135,000-79,153,000 | 18 kb | 22.7% | 24.2% | 1.0% | WWOX | 4.17 |
| chr8:34,719,000-34,759,000 | 40 kb | 22.2% | 0% | 0.5% | none | 0.15 |
| chr1:25,625,000-25,626,000 | 1 kb | 21.8% | 0% | 0% | MAN1C1 | 0.75 |
| chr10:18,797,000-18,811,000 | 14 kb | 21.3% | 0.5% | 0.5% | none | 0.24 |
| chr2:117,555,000-117,558,000 | 3 kb | 21.3% | 11.1% | 1.0% | none | 0.61 |
| chr8:5,146,000-5,159,000 | 13 kb | 20.8% | 28.8% | 0.5% | none | 1.31 |
| chr7:14,607,000-14,610,000 | 3 kb | 20.4% | 6.6% | 0% | DGKB | 1.36 |
| chr7:80,357,000-80,358,000 | 1 kb | 20.4% | 0% | 0% | –; CD36 | 0.73 |
| chr16:5,587,000-5,588,000 | 1 kb | 20.4% | 8.1% | 1.0% | RBFOX1 | 2.33 |

Several regions are only 1–3 kb wide, i.e. one or two bins just over the cutoff, so they are fragile. The two most "Yoruba-only" long regions (chr10:100.1 Mb and chr8:34.7 Mb) sit in low-recombination DNA (0.32 and 0.15 cM/Mb). Long ghost blocks there are expected, and segment calling may be easier there.

### Is the high frequency unusual?
- **Genome-wide rank:** every ≥20% region peak is above the 99.8th percentile of YRI bins and above the 99.8th percentile of all Yoruba-specific ghost regions. That is true by construction, since the regions were picked from the tail.
- **Circular shift (null_circular_shift.csv):**

  | threshold | observed | null mean (95th pct) | p (upper) |
  |---|---|---|---|
  | ≥10% | 192 | 339 (358) | 1.0 |
  | ≥20% | 15 | 64.6 (72) | 1.0 |
  | ≥25% | 2 | 33.0 (39) | 1.0 |

  There are *fewer* Yoruba-specific high-frequency regions than this null expects. High-frequency YRI ghost tends to sit where non-Africans also carry ghost, which fits an old, shared origin. **No excess.**
- **msprime neutral spectrum (null_msprime_neutral.csv):** the expected count is entirely model-dependent.
  - A single 44 kya pulse (close to the D&S 2020 point estimate) predicts **0** regions at ≥20% (and 0–81 at ≥10%), so the observed 15 (192) would be "too many."
  - The same model also under-produces the observed share of bins at ≥10% (0.07% or 0% vs 0.29% observed). So the toy model doesn't fit the overall spectrum, and the excess can't be read as selection.
  - A 125 kya pulse (Ne 10k) predicts about 27 at ≥20% and 461 at ≥10%, so the observed counts are *below* that.
  - A 290 kya pulse (Ne 10k) predicts about 217 at ≥20%.
  - With only 100 Mb simulated per scenario, the resolution is about 27 regions genome-wide.
  - **Verdict: the count does not beat any null robustly.**
- **Cross-check with D&S 2020 (crosscheck_DS2020_table1_genes.csv):** D&S's top high-frequency genes (ArchIE calls; YRI 67–83%) are NF1, KCNIP4, MTFR2, TRPS1 and HSD17B2. TRACE shows almost no Yoruba ghost there: max YRI 0–6% (NF1 0%, TRPS1 0%, MTFR2 0.5%, HSD17B2 5.1%, KCNIP4 6.0%). The two methods disagree on where high-frequency ghost DNA sits, which limits what either list alone can say. Note that D&S used a ≥50% cutoff tied to their own neutral simulation; TRACE never reaches 30% at Yoruba-specific sites.

### Gene functions (UniProtKB/Swiss-Prot summaries, fetched 2026-12-16)
- **CHUK** (https://www.uniprot.org/uniprotkb/O15111): serine kinase (IKK-alpha) with an essential role in NF-kappa-B signalling, activated by inflammatory cytokines, microbial products and cell stress.
- **SCD** (https://www.uniprot.org/uniprotkb/O00767): stearoyl-CoA desaturase; inserts the first cis double bond into saturated fatty acyl-CoAs, making 16:1 and 18:1 unsaturated fatty acids.
- **ERLIN1** (https://www.uniprot.org/uniprotkb/O75477): ER lipid-raft protein; mediates ER-associated degradation of IP3 receptors and helps regulate cellular cholesterol via SREBP signalling.
- **CWF19L1** (https://www.uniprot.org/uniprotkb/Q69YN2): splicing regulator that modulates global alternative splicing, including of immune-related genes.
- **PKD2L1** (https://www.uniprot.org/uniprotkb/Q9P0L9): non-selective cation channel (polycystin-2-like 1), permeable to Na+, K+, Mg2+ and Ca2+.
- **BLOC1S2** (https://www.uniprot.org/uniprotkb/Q6QNY1): BLOC-1 complex subunit, needed for biogenesis of lysosome-related organelles such as platelet dense granules and melanosomes.
- **TACR3** (https://www.uniprot.org/uniprotkb/P29371): receptor for the tachykinin neurokinin B; signals through G(q).
- **MSR1** (https://www.uniprot.org/uniprotkb/P21757): macrophage scavenger receptor; binds and internalizes modified LDL and various pathogen- and damage-associated molecules.
- **WWOX** (https://www.uniprot.org/uniprotkb/Q9NZC7): putative oxidoreductase and tumour suppressor at the FRA16D fragile site; involved in apoptosis and TGFB1/TNF signalling.
- **MAN1C1** (https://www.uniprot.org/uniprotkb/Q9NR34): alpha-1,2-mannosidase that trims mannose residues during maturation of N-linked glycans.
- **DGKB** (https://www.uniprot.org/uniprotkb/Q9Y6T7): diacylglycerol kinase that converts DAG to phosphatidic acid, switching between two lipid-signalling pathways.
- **CD36** (https://www.uniprot.org/uniprotkb/P16671): multifunctional receptor (fatty acid translocase) for ligands including thrombospondin, oxidized LDL and long-chain fatty acids.
- **RBFOX1** (https://www.uniprot.org/uniprotkb/Q9NWB1): RNA-binding protein that regulates alternative splicing by binding UGCAUGU elements.

**Known selection or adaptive-introgression signals in Africans:**
- **CD36:** Fry et al. 2009 report positive selection on a CD36 nonsense variant (rs3211938) in sub-Saharan Africa. That variant is at chr7:80,671,133 (hg38, Ensembl), about 313 kb from our 1 kb candidate bin (80,357,000). So the overlap is with the gene neighbourhood only, not the selected variant.
- **D&S 2020:** none of our candidates match their Table 1 genes.
- **Other regions:** no other selection scans were checked (searches for SCD/CHUK selection in Yoruba found nothing specific).

### Gene categories (results/gene_category_enrichment.csv)
- **≥20% set (13 genes):** no category survives multiple testing.
  - Best result: CD markers (CD36, MSR1), 2 observed vs 0.34 expected; region-permutation p = 0.064, length-matched p = 0.021 (q = 0.11).
  - Immune union: 2 vs 1.1 expected, p = 0.26.
  - All 8 individual immune categories: 0 genes, except CD markers.
- **≥10% set:**
  - **Keratinization:** 7 SPRR genes (all in the chr1q21 epidermal differentiation cluster), region-permutation p = 0.015 (q = 0.48), length-matched q = 0.006.
  - **Olfaction:** 9 OR genes, region-permutation p = 0.15, length-matched q = 0.034.
  - Both are gene-cluster effects; one region hits many family members. The cluster-aware region permutation does not support them after correction.
  - Immune union is *under*-represented (8 vs 16.9 expected).
- **Verdict: no robust gene-category signal.**

## Caveats
- TRACE detects only about half of real segments, and only those >50 kb, so frequencies are underestimates. "Absent outside Africa" partly means "not detected."
- Only 216 YRI haplotypes: 20% is about 44 haplotypes, so the counts are noisy.
- This is frequency only, with no haplotype-based selection statistics.
- The msprime model is a toy (constant Ne, a single pulse, no recombination-map variation), and the D&S and TRACE calls disagree strongly.
- The genetic map is not TRACE's map.
- Mainstream framing: the presence, timing and structure of African "ghost" ancestry are debated (see ../references.md: Cousins et al. 2025; Ragsdale et al. 2023 weakly structured stem). Nothing here distinguishes between those models.

## Files
- highfreq_analysis.py: tracks, regions, circular-shift null, enrichment, plot.
- null_msprime.py: neutral simulation null.
- crosscheck_ds2020.py: comparison with D&S 2020 Table 1 genes.
- run.log and sim.log: run logs.
- candidate_regions.csv (≥20%); results/candidate_regions_all_thresholds.csv; results/candidate_genes_T20.csv; results/null_circular_shift.csv; results/null_msprime_neutral.csv; results/gene_category_enrichment.csv; results/yri_freq_percentiles.csv; results/observed_spectrum.json; results/crosscheck_DS2020_table1_genes.csv.
- yri_ghost_frequency_manhattan.png.
- Scratch (HPA TSV, Beagle map, msprime venv) was deleted. To rerun, re-download HPA and the Beagle map into scratch/ and recreate the venv (python3 -m venv --system-site-packages scratch/venv && scratch/venv/bin/pip install msprime).

## Plain-language takeaway
TRACE does show a handful of Yoruba-specific ghost stretches at 20–29% frequency. But there are fewer than chance predicts, they don't beat a neutral model, and they're enriched for no gene type. On TRACE alone, there's no sign of adaptive ghost DNA. (Untested hypothesis.)
