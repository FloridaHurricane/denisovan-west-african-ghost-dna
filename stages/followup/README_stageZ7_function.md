# Stage Z7: Function check on chr10 block D

**Everything here is an untested hypothesis.** Open/public data only, free local Python, mainstream scientific framing. Date: 17 Dec 2026.

**Region:** hg19 `chr10:66,424,408–66,458,668` = hg38 `chr10:64,664,651–64,698,911` (10q21.2, 34,260 bp).
**Results file:** `/workspace/ghost-dna/followup/stageZ7/results/stageZ7_function.json`
**Script:** `/workspace/ghost-dna/followup/stageZ7/run_Z7.py`
**Bytes streamed:** ~29.9 MB total (logged in `stageZ7/bytes_Z7.log`, including initial UCSC track-list discovery probe). No scratch files left behind.

---

## Plain-English verdict
This 34,260-letter stretch on Chromosome 10 almost certainly looks like a **harmless leftover** rather than an active DNA switch doing something important:
- It sits in the middle of a huge **gene desert** — the nearest protein-making gene (`REEP3`) is more than **1 million letters** away.
- Across 100 vertebrate species, **less than 1%** of the stretch is evolutionarily protected, and the 83 letters that mark the D version are actually *less* protected than the rest of the stretch.
- The one weak medical hint inside the stretch (`rs7900909`, linked once to statin response) does **not** travel with the D version at all — it shows up in only **1 of 200 (0.5%)** African D copies versus **335 of 1,299 (25.8%)** ordinary African copies, and the statin study was done in Europeans who don't even carry the D version.
- No public gene-switch database links this stretch to any target gene, and GTEx shows **0** gene-activity hits. (One honest caveat: GTEx and most medical databases are mostly European, so only 5 of the 83 D-marker letters even show up in GTEx; we can't 100% rule out a subtle Africa-only effect without an African-ancestry expression dataset.)

---

## Check 1: Regulatory marks & evolutionary conservation (hg38 `chr10:64,664,651–64,698,911`)
Pulled via UCSC REST API (`api.genome.ucsc.edu`) and Ensembl REST API (`rest.ensembl.org`):
- **ENCODE3 cCREs (`encodeCcreCombined`):** **1** element — `EH38E1473474` (`64,690,317–64,690,644`, 327 bp, distal enhancer-like `dELS`).
- **ENCODE4 cCREs (`cCREregistry`):** **7** elements total:
  - **3 distal enhancer-like:** `EH38E2904428` (`64,682,075–64,682,421`, 346 bp), `EH38E1473474` (`64,690,317–64,690,644`, 327 bp), `EH38E4011286` (`64,690,729–64,690,926`, 197 bp).
  - **1 open-DNA + CTCF site (`CA-CTCF`):** `EH38E2904427` (`64,667,983–64,668,202`, 219 bp).
  - **3 open-DNA-only sites (`CA`):** `EH38E4011284`, `EH38E4011285`, `EH38E4011287`.
- **DNase open-DNA clusters (`wgEncodeRegDnaseClustered`):** **9** clusters.
- **Transcription-factor binding clusters (`encRegTfbsClustered`):** **9** clusters (`SPI1`, `EP300` ×2, `CTCF`, `MAFK`, `MAFF`, `SMARCA4`, `STAT3`, `FOS`).
- **Ensembl Regulatory Build:** **0** features.
- **GeneHancer (`geneHancerRegElements` / `geneHancerInteractions`):** **0** elements, **0** enhancer-gene links touching the block.
- **VISTA validated enhancers (`vistaEnhancersBb`):** **0**.
- **Conserved elements (`phastConsElements100way`):** **28** small elements totaling **325 bp** out of 34,260 bp (**0.95%** of the block).
- **Per-base conservation across 100 vertebrates:**
  - `phyloP100way`: mean **+0.0275**, median **+0.1723**, max **4.372**; **432 / 34,260 bases (1.26%)** with score ≥ 2.0 (**33** with score ≥ 3.0).
  - `phastCons100way`: mean **0.0771**, **1,365 bases (3.98%)** ≥ 0.5, **401** ≥ 0.8.
- **Overlapping transcripts (GENCODE V50 `knownGene` / `ncbiRefSeqCurated`):** **0** protein-coding genes and **0** RefSeq curated genes. **4 transcripts** of one uncharacterized long non-coding RNA (`ENSG00000228566`) overlap the block (its last exons land near `64.691–64.693 Mb`).

---

## Check 2: 83 D-marker sites vs regulatory & conserved elements
Reused the 83 D-specific marker sites from `stageX/results/D_specific_sites_hg38.json` (also checked 13 additional high-contrast sites in `stageY/haplotype_slices/chr10_D.npz`):
- Inside ENCODE3 cCRE (`EH38E1473474`): **2 / 83** (`64,690,401`, `64,690,465`).
- Inside ENCODE4 cCREs: **10 / 83** (5 in `EH38E2904428`, 2 in `EH38E1473474`, 1 each in `EH38E4011285`, `EH38E4011286`, `EH38E4011287`).
- Inside DNase clusters: **6 / 83**.
- Inside TF binding clusters: **5 / 83** (`EP300`, `CTCF`, `MAFK`).
- Inside Ensembl Regulatory Build: **0 / 83**.
- Inside exons of uncharacterized lncRNA `ENSG00000228566`: **3 / 83** (`64,691,487`, `64,691,506`, `64,692,978`).
- Inside `phastConsElements100way`: **1 / 83** (`64,683,002`, `phastCons=0.969`, `phyloP=+0.316`, outside any ENCODE element).
- With `phyloP100way >= 2.0`: **1 / 83** (`64,668,339`, `phyloP=+2.051`, `phastCons=0.028`, inside an `EP300` cluster).
- **Overall conservation of D-markers:** mean `phyloP100way` = **−0.359** (below the whole-block average of +0.028); mean `phastCons100way` = **0.047** (below the block average of 0.077). Every one of the 5 D-markers inside `EH38E2904428` has a negative `phyloP` (−0.64 to −1.76).

---

## Check 3: The statin SNP (`rs7900909`)
- **Position:** hg38 `chr10:64,688,715` (hg19 `chr10:66,448,472`), alleles `T/C`.
- **GWAS Catalog record:** Barber et al. 2010 (*PLoS One*, PMID 20339536, `GCST000635`), 3,928 European-ancestry individuals, trait "Response to statin therapy", effect allele `C`, p = `8e-6` (below the standard `5e-8` threshold).
- **Is it a D-marker?** **No.**
- **Does the `C` allele travel with D?** **No — it is almost completely absent from D:**
  - African D carriers: **1 / 200 copies (0.5%)** carry `C` (99.5% carry `T`).
  - Middle East D carriers: **0 / 11 copies (0.0%)** carry `C`.
  - African non-carriers: **335 / 1,299 copies (25.8%)** carry `C`.
  - Non-African non-carriers: **760 / 3,018 copies (25.2%)** carry `C`.
  - Altai Denisovan & Vindija Neanderthal: both homozygous `T/T` (0 copies of `C`).
  - Correlation with D in Africans: $r^2 = 0.042$ ($D = -0.029$, $D' = 0.978$ — negative association).

---

## Check 4: Surrounding genes within ±2 Mb & 3D layout
From GENCODE V50 (`knownGene`) on hg38 `chr10:62,664,651–66,698,911`:
- **Nearest non-coding features:**
  - `ENSG00000228566` (uncharacterized lncRNA): overlaps block (0 kb)
  - `ANXA2P3` (processed pseudogene): **126.7 kb** downstream (`+126,660 bp`)
  - `LINC02671` (lncRNA): **202.2 kb** downstream (`+202,224 bp`)
- **All 7 protein-coding genes within ±2 Mb:**
  1. `REEP3` — **1,039.5 kb** (1.04 Mb) upstream
  2. `JMJD1C` — **1,142.8 kb** (1.14 Mb) upstream
  3. `CTNNA3` — **1,213.5 kb** (1.21 Mb) downstream
  4. `NRBF2` — **1,507.8 kb** (1.51 Mb) upstream
  5. `EGR2` — **1,845.5 kb** (1.85 Mb) upstream
  6. `ADO` — **1,856.2 kb** (1.86 Mb) upstream
  7. `ENSG00000285837` — **1,992.6 kb** (1.99 Mb) upstream
- **3D contacts / enhancer-gene links:**
  - **GeneHancer (`geneHancerInteractions`):** 15 interactions in ±200 kb, **0** touching our block.
  - **TAD / Hi-C / ABC predictions:** UCSC `tadsEncode` and `hicAndMicroC` container tracks could not be fetched directly via the lightweight UCSC REST API, and no small open ABC/4DN REST endpoint returned contact data for this gene desert. We therefore cannot assign a 3D target gene from public Hi-C/ABC maps here.

---

## Check 5: eQTLs & GWAS within ±200 kb
- **GTEx v8 & v10 (`gtexportal.org/api/v2`):**
  - Positive control (`SORT1 rs12740374`) returned **39** significant eQTL hits, confirming the API query works.
  - Only **5 of 83** D-markers (`rs7078989`, `rs13376911`, `rs1915668`, `rs12257874`, `rs73301991`) are even present in the GTEx v8 variant panel (because GTEx is ~85% European and D is absent outside Africa).
  - **0** significant eQTL hits in GTEx v8 or GTEx v10 across all 83 D-markers and `rs7900909`.
- **EBI eQTL Catalogue:** REST API v2 is retired (HTTP 410).
- **GWAS Catalog within ±200 kb (`chr10:64,464,651–64,898,911`):**
  - **32** hits in UCSC `gwasCatalog` (**100** association rows in GWAS Catalog v2 API).
  - Only **1** (`rs7900909`) lies inside the block.
  - Closest flanking hits (`rs61857860` at +10.8 kb for externalizing behaviour, `rs6479995` at −16.7 kb for blood sphingadienine in elite athletes, `rs68049022` at −17.4 kb for leisure screen time, `rs10995995` at +24.9 kb, `rs16920206` at +26.4 kb) all have low correlation with D in Africans ($r^2 \le 0.17$, mostly $< 0.03$) and come from mostly-European studies.

---

## Sources (open/public data)
- UCSC Genome Browser REST API (`api.genome.ucsc.edu`, Kent et al. 2002; ENCODE3/4 cCREs, DNase/TFBS clusters, GENCODE V50 `knownGene`, `ncbiRefSeqCurated`, `phyloP100way`, `phastCons100way`, `phastConsElements100way`, GeneHancer, VISTA, `gwasCatalog`).
- Ensembl REST API (`rest.ensembl.org`, Martin et al. 2023; GRCh38 variation & Regulatory Build).
- NHGRI-EBI GWAS Catalog REST API v2 (`ebi.ac.uk/gwas/rest/api/v2`, Sollis et al. 2023; Barber et al. 2010 PMID 20339536).
- GTEx Portal API v2 (`gtexportal.org/api/v2`, GTEx Consortium 2020, v8 & v10).
- Reused local phased haplotypes & archaic calls from `stageX/`, `stageY/`, and `stageZ4/` (gnomAD HGDP+1KG v3.1.2 phased v2, Koenig et al. 2024; Altai Denisovan & Vindija 33.19 Neanderthal, Prüfer et al. 2014/2017).
