# Hypothesis #3: X-Chromosome & Sperm/Testis-Gene "Blank-Spot" Test

**Date:** 18 Dec 2026  
**Status:** DONE  
**Everything here is an untested hypothesis**, built from openly licensed public data using free local Python on the shared computer.

**Outputs in this folder:**
- Machine-readable summary: `x_sperm_depletion_summary.json`
- Per-stretch gene overlap table (all 203 stretches): `gene_overlap_203.tsv`
- Summary chart: `x_sperm_depletion_summary.png`
- chrX Tier 1 & annotated tables: `chrX_tier1_exact.jsonl`, `chrX_deep21_annotated.json`, `partA_chrX_stats.json`, `partB_sperm_stats.json`

---

## Plain-English Verdict

**There is NO X-chromosome or sperm-gene "fertility blank spot" in our 203 verified deep African stretches.**

1. **X chromosome (Part A):** Our original 203-stretch catalog only scanned chromosomes 1–22, so we ran the exact same full-chromosome screen and females-only verification on the non-PAR X chromosome (**108.71 Mb** strict-masked, **5.27%** of the 2,064.55 Mb autosomal callable genome).
   - At the **exact autosomal threshold** (`d_blk_ord >= 28.0`, `f_blk_ooa <= 0.015`), chrX has **7** clean non-duplicated deep stretches (**6** mystery/"neither", **1** Both-archaic at `chrX:84.83 Mb`, **0** Denisovan-only, **0** Neanderthal-only) vs **10.69** expected by raw length (**0.66x**, `p = 0.33`) and **8.02** expected after `0.75x N_e` scaling (**0.87x**, `p = 0.90`).
   - For the **34 Denisovan-looking** set, the expected count on chrX is only **1.79** raw (**1.34** `N_e`-adjusted), so seeing **0** at the raw threshold (`p = 0.33–0.52`) is underpowered and consistent with chance.
   - Once you adjust for chrX's ~20% lower mutation rate (`mu_X / mu_A ≈ 0.80`, i.e. `d_blk_ord >= 22.4`), a **clean, non-duplicated Denisovan-looking stretch DOES appear on chrX** (`chrX:4,400,000–4,434,000`, `d_blk_ord = 25.9`, `den_adv = +20.0`, `vin_adv = -11.3`, `f_AFR = 13.3%`, `f_OOA = 0.0%`, intergenic), giving **1** Denisovan-looking (vs 1.79 raw / 1.34 `N_e`, `p = 0.93–1.00`) and **14** mystery/"neither" stretches (vs 7.06 raw / 5.29 `N_e`, `p = 0.027 / 0.0024` — enriched, not depleted).

2. **Sperm-making / testis-enriched genes on autosomes (Part B, all 203 stretches vs 2,000 matched random strict-masked autosomal windows):**
   - **Overall protein-coding genes ARE depleted (a general gene-desert skew):**
     - **All 203:** **87/203 (42.9%)** overlap a protein-coding gene body vs **114.1 ± 7.1** expected (**0.76x**, `p = 0.0010`).
     - **34 Denisovan-looking:** **12/34 (35.3%)** vs **19.5 ± 2.9** expected (**0.62x**, `p = 0.015`; ±50 kb: **14/34 = 41.2%** vs **23.5**, **0.60x**, `p = 0.0040`).
     - **134 mystery/"neither":** **55/134 (41.0%)** vs **75.2 ± 5.7** expected (**0.73x**, `p = 0.0020`).
     - **20 Neanderthal-only** (55.0%, 0.93x, `p = 0.86`) and **15 Both-archaic** (60.0%, 1.17x, `p = 0.67`) are not depleted.
   - **Sperm & testis genes are NOT depleted** across any of our three independent definitions (GO spermatogenesis, HPA v26.0 testis-enriched, GTEx v8 testis ≥4x):
     - **34 Denisovan-looking:** Gene body: **0/34** GO sperm (exp 0.59, `p = 1.00`), **0/34** HPA testis (exp 0.58, `p = 1.00`), **1/34** GTEx testis ≥4x (`MS4A18`, exp 0.93, 1.07x, `p = 1.00`). ±50 kb: **1/34** GO sperm (exp 1.22, 0.82x, `p = 1.00`), **1/34** HPA testis (exp 1.28, 0.78x, `p = 1.00`), **2/34** GTEx testis ≥4x (exp 1.93, 1.03x, `p = 1.00`).
     - **134 mystery/"neither":** Gene body: **3/134** GO sperm (exp 2.38, 1.26x, `p = 0.86`), **9/134** HPA testis (exp 2.36, **3.82x**, `p = 0.0010`; **7** unique loci after collapsing adjacent windows in `SPATA7` and `VRK3`), **6/134** GTEx testis ≥4x (exp 3.89, 1.54x, `p = 0.39`). ±50 kb: **4/134** GO sperm (0.86x, `p = 1.00`), **11/134** HPA testis (2.03x, `p = 0.045`), **7/134** GTEx testis ≥4x (0.85x, `p = 0.86`).
     - **All 203:** Gene body: **3/203** GO sperm (exp 3.54, 0.85x, `p = 1.00`), **11/203** HPA testis (exp 3.56, **3.09x**, `p = 0.0010`; **8** unique merged loci), **10/203** GTEx testis ≥4x (exp 5.83, 1.72x, `p = 0.14`). ±50 kb: **6/203** GO sperm (0.85x, `p = 0.89`), **15/203** HPA testis (1.84x, `p = 0.036`), **13/203** GTEx testis ≥4x (1.05x, `p = 0.94`).
   - **Between-group tests:** No significant difference between the 34 Denisovan-looking and 134 mystery stretches on any sperm/testis gene set (Fisher `p = 0.21–1.00`).

---

## Downloads & Open-Data Citations
- **Total new downloads:** **224.60 MB** (logged in `bytes_downloaded.log`; well under the 400 MB cap; `scratch/` deleted).
- **Sources:**
  - 1000 Genomes Project Phase 3 (`v5c` sites, `v1c` chrX genotypes, `20141020` chrX strict mask, GRCh37/hg19; *Nature* 2015, open access).
  - Altai Denisovan & Vindija 33.19 Neanderthal high-coverage chrX VCFs (`mq25_mapab100`, Max Planck Institute EVA; Meyer et al. 2012; Prüfer et al. 2017).
  - UCSC Genome Browser hg19 `genomicSuperDups` & `refGene` tracks (Kent et al. 2002).
  - Human Protein Atlas v26.0 (Ensembl 109, GRCh38, CC BY 4.0; Uhlén et al. 2015).
  - GTEx v8 median gene TPM by tissue (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz`, open access; GTEx Consortium 2020).
  - Gene Ontology human annotations (`goa_human.gaf.gz`, Gene Ontology Consortium, CC BY 4.0).
