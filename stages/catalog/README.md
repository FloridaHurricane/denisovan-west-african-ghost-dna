# Genome-Wide Catalog of Deep Archaic-Matching Stretches

**Date:** 17 Dec 2026  
**Status:** DONE  
**Everything here is an untested hypothesis**, built from openly licensed public data using free local Python on the shared computer.

**Key files:**
- Plan: `PLAN.md`
- Full verified table (101 stretches): `results/catalog_full.tsv`
- Machine-readable summary: `results/catalog_summary.json`
- Chart: `catalog_genomewide_deep_stretches.png`
- Scripts: `tier1_scan.py`, `tier2_verify.py`, `analyze_and_plot.py`

---

## Plain-English Summary

Earlier stages focused on one eye-catching 34.3-kb stretch of DNA on Chromosome 10 (`chr10 block D`, hg19 `chr10:66,424,408–66,458,668`; hg38 `chr10:64,664,651–64,698,911`) that is found almost only in Africans, closely matches the Siberian Denisovan, and splits from ordinary Africans about 4.2–4.8 million years ago.

> **Later correction (follow-up 3 and part 6):** block D's 4.52 Ma split age in the table below is chimp-calibrated. With gorilla calibration the age is about **3.41 Ma** (uncalibrated 3.42 Ma), because block D's low human-chimp divergence does not reflect a slower local mutation rate. See [followup3/README.md](followup3/README.md) and [followup5/README.md](followup5/README.md). Untested hypothesis.

Here we searched **all 22 numbered chromosomes** to ask two simple questions:
1. **Is `chr10 block D` one of a kind, or one of several?**
2. **Does the whole-genome count match the ancient-leftover idea or an ancient mixing event?**

### Short Answer
- **`chr10 block D` is NOT one of a kind — it is #4 out of 34 verified Denisovan-only deep stretches across the human genome.**
- **The whole-genome count strongly favors ancient leftovers over ancient Denisovan mixing:**
  - We found **34** clean African-only stretches that share new mutations specifically with the Denisovan (**42** including ancestral/mixed matches), **20** that share new mutations specifically with Neanderthals (**30** total), **15** that match both archaics equally, and **145** deep African-only stretches (like *MUC7*) that match neither archaic.
  - Under the **ancient-leftover idea** (from Stage Z11's real-shuffling-map simulations), a human genome is expected to carry **7 to 57** Denisovan-matching stretches by chance. Our count of **34** lands right in the middle of that range.
  - Under even a **1% ancient Denisovan-side mixing pulse** (50,000–250,000 years ago), the genome should carry **258 to 792** stretches — **8× to 23× more** than we see.
  - Three extra clues also point to ancient leftovers:
    1. **Rough balance between Denisovan-only (34) and Neanderthal-only (20):** A Denisovan-only mixing event would produce mostly Denisovan matches, not dozens of Neanderthal-only mirror images (including *KCNIP4*, which our blind scan automatically rediscovered).
    2. **Old match ages:** Across the 34 verified Denisovan-only stretches, the typical split from the Altai Denisovan is **1.26 million years** (range 0.54–3.12 million years) — right around or older than the ~600,000–800,000-year human–Denisovan split, not a young recent-mixing signature.
    3. **Slow-shuffling coldspots:** The 17 deepest stretches (>=4 million years old) sit in regions that shuffle almost half as fast as the genome average (**0.68 cM/Mb** vs. ~1.20 cM/Mb), where very old DNA pieces survive unbroken much longer.

---

## How the Two-Tier Search Worked

1. **Whole-genome screen (0 MB new download):** Reused the cached 22-chromosome 1000 Genomes Phase 3 scan (`stageZ5/results/sites_2kb.npz`, 77,818,345 DNA letter differences) to pull the complete, non-overlapping union of **458 candidate regions** across all 22 autosomes (34-kb windows with >=50 Africa-only variants at >=10% frequency, extra 20-kb windows with >=42 variants, and extra 34-kb windows with >=65 variants at >=8% frequency) plus 2 reference controls (`chr10 block D` and `MUC7`).
2. **Tier 1 (458 genome-wide loci + 2 controls; 405 callable):** Streamed 1000 Genomes Phase 3 (1,322 African copies; 2,992 European/East Asian/South Asian copies), Altai Denisovan, and Vindija 33.19 Neanderthal. Found **94** deep African-only stretches (`<=1.5%` outside Africa) that are closer to Denisovan and/or Neanderthal than ordinary Africans are, plus **145** deep stretches that match neither archaic.
3. **Tier 2 (all 94 archaic-closer hits + 6 deepest ghost stretches + *MUC7* = 101 loci):** Checked every hit against:
   - **UCSC Segmental Duplications (hg19):** Removed **5** copy-trap duplication artifacts.
   - **Ensembl EPO primate alignments (chimp, gorilla, orangutan):** Measured the local human–chimp change rate to adjust every split date against the 360-window random baseline (removing **2** stretches that became shallow after rate adjustment), and counted **shared new mutations** on the African stretch shared only with Denisovan, only with Neanderthal, with both, or with neither.
   - **Altai Neanderthal (EVA hg19):** Confirmed Neanderthal consistency across two Neanderthal genomes.
   - **UCSC Recombination Rate & RefSeq Genes (hg19):** Measured local DNA shuffling speed (cM/Mb) and nearby genes.

---

## Headline Counts (Clean Non-Duplicated Deep Stretches, >= 1.8 Million Years)

| Category | Verified Count | Notes |
|---|---:|---|
| **Denisovan-only (shared new mutations)** | **34** | Median split from ordinary Africans: **2.95 Ma**; from Denisovan: **1.26 Ma**. Includes `chr10 block D` at **#4**. |
| Denisovan-closer (ancestral/mixed) | 8 | Closer to Denisovan, fewer than 5 Denisovan-only new mutations. |
| **Neanderthal-only (shared new mutations)** | **20** | Mirror images of `chr10 block D`. Includes *KCNIP4* at #17 (0 Den, 19 Nea new mutations). |
| Neanderthal-closer (ancestral/mixed) | 10 | Closer to Neanderthal, ancestral/mixed mutations. |
| **Both archaics equally** | **15** | Classic pre-split ancient leftovers (e.g., `chr4:77.28 Mb` with 54 shared new mutations with both). |
| **Total clean archaic-closer stretches** | **87** | 5 copy-trap duplications + 2 shallow-after-rate-check removed from the 94 Tier 1 hits. |
| Deep ghost (matches neither archaic) | 145 in Tier 1 (6 + *MUC7* verified in Tier 2) | Example: *MUC7* (4.14 Ma, 41 Africa-only new mutations, 0 Den, 0 Nea). |

---

## Top 10 Verified Denisovan-Only Deep Stretches (Ranked by Rate-Adjusted Split Age)

| Rank | Location (hg19) | Size | African Share | Split vs. Ordinary Africans | Split vs. Denisovan | New Mutations (Den-only / Nea-only) | Shuffling (cM/Mb) | Nearby Genes |
|---:|---|---:|---:|---:|---:|---:|---:|---|
| 1 | `chr7:88.16–88.19 Mb` | 34 kb | 8.8% | **5.48 Ma** | 1.74 Ma | 18 / 0 | 0.56 | intergenic |
| 2 | `chr1:197.78–197.81 Mb` | 34 kb | 9.1% | **5.25 Ma** | 0.93 Ma | 28 / 0 | 0.54 | intergenic |
| 3 | `chr10:57.46–57.50 Mb` | 34 kb | 10.9% | **4.71 Ma** | 1.86 Ma | 30 / 0 | 0.89 | intergenic |
| **4** | **`chr10:66.43–66.46 Mb` (Block D)** | **34 kb** | **13.1%** | **4.52 Ma** | **2.64 Ma** | **17 / 0** | **0.68** | **intergenic** |
| 5 | `chr7:50.49–50.53 Mb` | 34 kb | 8.4% | **4.32 Ma** | 0.79 Ma | 39 / 0 | 1.23 | *DDC, FIGNL1, IKZF1* |
| 6 | `chr5:29.63–29.66 Mb` | 34 kb | 14.6% | **4.19 Ma** | 1.75 Ma | 19 / 5 | 1.21 | intergenic |
| 7 | `chr14:41.65–41.68 Mb` | 34 kb | 12.6% | **4.02 Ma** | 1.21 Ma | 25 / 0 | 0.25 | intergenic |
| 8 | `chr11:23.05–23.08 Mb` | 34 kb | 12.9% | **3.95 Ma** | 0.87 Ma | 24 / 0 | 1.42 | intergenic |
| 9 | `chr8:101.69–101.73 Mb` | 34 kb | 21.9% | **3.85 Ma** | 1.65 Ma | 11 / 0 | 2.09 | *MIR7705, PABPC1* |
| 10 | `chr8:40.95–40.98 Mb` | 34 kb | 12.5% | **3.76 Ma** | 0.87 Ma | 44 / 0 | 1.36 | intergenic |

*(Full 101-locus verified table in `results/catalog_full.tsv`.)*

---

## Downloads & Open-Data Citations
- **Total new bytes downloaded:** **1,461.81 MB (1.46 GB)** logged in `bytes_catalog.log` (under the 2.0 GB plan threshold; scratch deleted, 1.3 MB retained).
- **Open datasets used:**
  - 1000 Genomes Project Phase 3 (`v5b` genotypes & `v5c` sites, GRCh37/hg19; *Nature* 2015, open access): `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/`
  - Altai Denisovan, Vindija 33.19 Neanderthal, and Altai Neanderthal high-coverage VCFs (`mq25_mapab100`, Max Planck Institute EVA; Meyer et al. 2012; Prüfer et al. 2014, 2017): `https://cdna.eva.mpg.de/neandertal/Vindija/VCF/`
  - Ensembl EPO primate alignments & GRCh37-to-GRCh38 coordinate mapping (Ensembl REST API, open access): `https://rest.ensembl.org/`
  - UCSC Genome Browser hg19 tracks (`genomicSuperDups`, `recombRate`, `refGene`; Kent et al. 2002): `https://api.genome.ucsc.edu/`
  - Stage Z11 empirical-recombination-map `msprime` simulations (`stageZ11/results/stageZ11_summary.json`, HapMap II GRCh37 genetic map).
