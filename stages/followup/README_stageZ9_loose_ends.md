# Stage Z9: Closing the Three Loose Ends on the Chromosome 10 Stretch (Untested Hypothesis)

**Everything here is an untested hypothesis.** Open data only, free local Python (<= 2 workers), mainstream scientific framing. Date: 17 Dec 2026.

Code and raw results: `followup/stageZ9/` (`run_baseline_360.py`, `analyze_baseline.py`, `check2_ancient_africa.py`, `check2_dmg.py`, `check3_chagyrskaya.py`, `plot_Z9.py`, `results/`). Chart: `followup/plots/stageZ9_loose_ends.png`.

## Plain-English Summary

After the genome-wide count (Stage Z5) showed that our Chromosome 10 stretch (`hg19 chr10:66,424,408–66,458,668`, `hg38 chr10:64,664,651–64,698,911`, 34.3 kb; carried by ~13% of African copies and 0% outside Africa; closest match the Siberian Altai Denisovan) fits a rare ancient leftover rather than a hidden mixing event, three loose ends remained. Here is what each check found:

1. **Check 1 — Bigger random comparison (362 clean random 34.3-kb stretches across all 22 autosomes, excluding segmental duplications and assembly gaps):**
   - **The 4.2–5.5 million year split is genuinely extreme, not a small-sample fluke.** Against 362 random stretches, chr10's African-vs-Denisovan split (**5.31–5.47 million years**) ranks **#2 out of 363** (**99.7th percentile**, top 0.3% of the genome). Its Denisovan-vs-Vindija split (**5.16–5.47 million years**) ranks **#3 out of 363** (**99.5th percentile**). And the split between the ordinary and odd African DNA groups (**4.20–4.80 million years**) ranks **#2 to #3 out of 327** (**99.4th–99.7th percentile**).
   - **Only 1 to 3 random stretches out of 362 reach 4+ million years** (about 0.3%–0.8%). The handful of very old random stretches we hit sit near immune/cell-death or metabolic genes (`TNFRSF10D` on chr8, `MTARC2` on chr1, `RNF144B` on chr6); none of our 362 random stretches landed inside the HLA region on chr6.
   - **Bottom line:** Chr10 block D really is one of the oldest stretches in the genome. Because ~0.3% of ~80,000 genome windows still means a couple hundred ultra-old stretches exist across the genome — and Stage Z7 found no genes or strong evolutionary protection inside chr10 block D — extreme tail-of-luck survival in a slow-shuffling spot (0.52 cM/Mb) remains the simplest explanation, though we cannot completely rule out that nature kept both versions on purpose for a hidden reason.

2. **Check 2 — More ancient Africans (15 newly read-checked open ENA genomes across West-Central, East, Southern, and North Africa, plus 6 from Stage Z1):**
   - **Four new ancient African carriers push direct ancient-DNA proof of the odd D version back from ~1,900 years ago to ~7,800 years ago, across three major regions of sub-Saharan Africa:**
     - **Shum Laka I10872 (Cameroon, West-Central Africa, ~7,771 years old):** carries D on **one copy** (18/83 markers covered; 21 D vs. 21 ordinary reads, **50.0%**; at damage-proof non-C→T/G→A sites: **15 D vs. 15 ordinary reads, 50.0%** across 7 sites). The other three Shum Laka individuals (I10871 ~7,913 BP, I10873 ~3,097 BP, I10874 ~3,135 BP) carry only the ordinary version — giving 1 of 8 chromosomes (12.5%) at Shum Laka, right in line with the ~13% modern African rate.
     - **Kisese II I8821 (Tanzania, East Africa, ~7,070 years old):** carries D on **one copy** (14/83 markers; 11 D vs. 7 ordinary reads, **61.1%**; damage-proof sites: **8 D vs. 6 ordinary reads, 57.1%** across 7 sites).
     - **South Africa I9133 (Western Cape, ~2,000 years old, Skoglund 2017 shotgun):** carries D on **one copy** (75/83 markers; 82 D vs. 110 ordinary reads, **42.7%**; damage-safe transversions: **34 D vs. 46 ordinary, 42.5%**).
     - **Champagne Castle cha001 (Drakensberg, South Africa, ~355 years old):** carries D on **one copy** (17/83 markers; 21 D vs. 13 ordinary reads, **61.8%**; damage-safe transversions: **8 D vs. 3 ordinary, 72.7%**).
   - **Mota (Ethiopia, ~4,470 years old, ~17x whole-genome shotgun from Lipson 2022):** decisively **ordinary (no D)** across 81 of 83 markers (4 D vs. 1,378 ordinary reads, **0.3%**; damage-safe transversions: 1 D vs. 448 ordinary, **0.2%**).
   - **Ancient North Africans (Morocco ~6,355–7,569 BP and Tunisia Punic ~2,485 BP):** all four are decisively **ordinary (0% D)**, including 51x Ifri Ouberrid (`oub002`: 2 D vs. 4,221 ordinary) and 13x Skhirat-Rouazi (`skh001`: 0 D vs. 1,063 ordinary).
   - **Bottom line:** The odd chr10 stretch was already widespread across West-Central, East, and Southern Africa at least **7,800 years ago**, and absent in ancient North Africans — matching an old sub-Saharan African variant.

3. **Check 3 — Chagyrskaya 8 Neanderthal (Mafessoni et al. 2020, PNAS; ~80,000 years old, 28.2x coverage from MPI-EVA open BAM):**
   - **Chagyrskaya carries 100% ordinary DNA and 0% of the odd D version.**
   - All **83 of 83** D-tagging markers are homozygous ordinary (2,313 ordinary reads vs. 18 D reads, 0.77% from ancient DNA damage; at the 30 damage-safe transversion markers: **0 of 829 reads = 0.00% D**).
   - **0 of 17** shared (African D + Altai Denisovan) new mutations appear in Chagyrskaya (0 of 14 in the clean 19.3-kb core), and **0 of 6** D-private new mutations appear in Chagyrskaya.
   - **27 of 28** ordinary African new mutations are shared with Chagyrskaya (23 of 24 in the clean core) — identical to Vindija and Altai Neanderthals (**27 of 28** shared across all three high-coverage Neanderthals).
   - **Bottom line:** All three high-coverage Neanderthals (Vindija, Altai, and Chagyrskaya) carry only the ordinary version. Neanderthals truly lacked the odd chr10 stretch.

---

## Check 1 Details: 362 Clean Random 34.3-kb Autosomal Windows

We extended Stage Z6's 39-window baseline by sampling **330 new** non-overlapping random autosomal 34,260-bp windows (`seed=20261218`), excluding telomeres (3 Mb), chr10 block D ±1 Mb, UCSC hg38 assembly gaps (`gap.txt.gz`), UCSC hg38 segmental duplications (`genomicSuperDups.txt.gz`), and windows without a 1-to-1 hg19 chain block. **326** passed callable-base QC (`L_call >= 2,000`), and **36 of 39** Z6 windows were free of SegDups/gaps, giving **362 clean random windows** (exact Z6 callable-letter clock using 200 deterministic gnomAD HGDP+1KG African copies, Ensembl 4-ape EPO alignment, Altai Denisovan snpAD VCF, and Vindija 33.19 Neanderthal snpAD VCF, calibrated by local human-chimp divergence `hc_fac = d_HC / 0.0123`). On all 326 new windows we also computed the deepest split between two distinct African DNA groups (each >= 5% of African copies, `t_AA_2grp_cal`).

| Measure (calibrated, thousands of years) | N | Median | 95th pct | 99th pct | Max | >=4 Ma | >=5 Ma | Chr10 Full 34.3 kb (Rank, Pct) | Chr10 Core 19.3 kb (Rank, Pct) |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| Mean within-Africa split (`t_AA_cal`) | 362 | 810k | 1,450k | 1,867k | 2,454k | 0 | 0 | 1,020k (#90/363, 75.4%) | 857k (#159/363, 56.4%) |
| Ordinary Africa vs. Vindija (`t_AVin_cal`) | 362 | 1,268k | 2,575k | 3,597k | 6,513k | 3 | 2 | 1,400k (#150/363, 58.8%) | 1,140k (#214/363, 41.2%) |
| **Africa vs. Altai Denisovan (`t_ADen_cal`)** | **362** | **1,297k** | **2,583k** | **3,398k** | **6,111k** | **1** | **1** | **5,470k (#2/363, 99.72%)** | **5,310k (#2/363, 99.72%)** |
| Africa vs. Altai Denisovan, uncalibrated | 362 | 1,320k | 2,832k | 3,600k | 12,975k | 1 | 1 | 4,330k (#2/363, 99.72%) | 4,480k (#2/363, 99.72%) |
| **Altai Denisovan vs. Vindija (`t_DenVin_cal`)** | **362** | **951k** | **2,592k** | **3,598k** | **6,893k** | **3** | **2** | **5,470k (#3/363, 99.45%)** | **5,160k (#3/363, 99.45%)** |
| **Deepest 2-group African split (`t_AA_2grp_cal`)** | **326** | **1,297k** | **2,405k** | **3,810k** | **4,858k** | **2** | **0** | **4,196k (#3/327, 99.39%)** | **4,802k (#2/327, 99.69%)** |
| Max pairwise African split (`t_AA_max_cal`) | 326 | 1,911k | 3,365k | 4,536k | 6,448k | 6 | 3 | 4,196k (#5/327, 98.77%) | 4,802k (#4/327, 99.08%) |

### Very Deep Random Windows (>= 3.8 Ma on African-vs-Denisovan, Denisovan-vs-Vindija, or 2-group African split)

| Window (hg38) | `hc_fac` | Africa–Denisovan | Denisovan–Vindija | 2-Group Africa | In HLA/MHC? | Overlapping Ensembl Genes |
|---|---:|---:|---:|---:|---|---|
| `chr1:220,749,328–220,783,588` | 0.98 | 2,008k | **6,893k** | **4,613k** | No | `MTARC2` |
| `chr8:23,129,501–23,163,761` | 2.13 | **6,111k** | **5,962k** | 0k | No | `TNFRSF10D` (TRAIL immune/cell-death receptor, high local mutation rate) |
| `chr1:221,644,182–221,678,442` | 1.08 | 3,139k | 1,514k | **4,858k** | No | `ENSG00000306602` |
| `chr6:18,437,454–18,471,714` | 0.70 | 3,344k | **4,791k** | 3,849k | No (~10 Mb from MHC) | `RNF144B` (immune-related ubiquitin ligase) |
| `chr4:114,210,827–114,245,087` | 0.93 | 2,717k | 495k | 3,871k | No | *(none)* |
| `chr12:42,761,234–42,795,494` | 0.82 | 3,854k | 946k | 794k | No | `ENSG00000304126` |

---

## Check 2 Details: Ancient African Genomes at Chr10 Block D (Read-Level)

Streamed only `chr10:66,424,200–66,458,900` (hg19) via HTTP range requests from open indexed ENA BAMs (MAPQ >= 20, baseQ >= 20), scored at the 83 D-tagging markers (and 30 damage-safe transversion markers) from Stage X/Z1. Note: `I4426_new_all.1240k.bam` (Malawi) returned HTTP 404 on ENA and was skipped; `doo001` (Doonside, South Africa) had only 1 covered marker (unclear).

| Sample | Region / Site | Age | Markers Covered (of 83) | All-Site Reads (D / Ord, % D) | Damage-Safe Transversion Reads (D / Ord, % D) | Call | Source / ENA Accession |
|---|---|---|---:|---|---|---|--|
| **Shum Laka I10871** | Shum Laka, Cameroon | ~7,913 BP | 43 | 0 / 144 (0.0%) | 0 / 25 (0.0%) | Ordinary (no D) | Lipson 2020/2022 (`PRJEB49291` / `ERR7720085`) |
| **Shum Laka I10872** | Shum Laka, Cameroon | ~7,771 BP | 18 | **21 / 21 (50.0%)** | 1 / 4 (20.0%); **damage-proof non-C→T/G→A: 15 / 15 (50.0%, 7 sites)** | **D (one copy)** | Lipson 2020/2022 (`PRJEB49291` / `ERR7720086`) |
| **Ifri Ouberrid (oub002)** | Morocco | ~7,569 BP | 83 | 2 / 4,221 (0.0%) | 1 / 1,540 (0.1%) | Ordinary (no D) | Simões 2023 (`PRJEB59008` / `ERR10867581`) |
| **Kaf Taht el-Ghar (ktg005)** | Morocco | ~7,368 BP | 73 | 0 / 146 (0.0%) | 0 / 53 (0.0%) | Ordinary (no D) | Simões 2023 (`PRJEB59008` / `ERR10867584`) |
| **Kisese II I8821** | Kisese II, Tanzania | ~7,070 BP | 14 | **11 / 7 (61.1%)** | 1 / 0 (100%); **damage-proof non-C→T/G→A: 8 / 6 (57.1%, 7 sites)** | **D (one copy)** | Lipson 2022 (`PRJEB49291` / `ERR7720083`) |
| **Skhirat-Rouazi (skh001)** | Morocco | ~6,355 BP | 83 | 0 / 1,063 (0.0%) | 0 / 485 (0.0%) | Ordinary (no D) | Simões 2023 (`PRJEB59008` / `ERR10867587`) |
| **Mota (I5950 WGS)** | Mota Cave, Ethiopia | ~4,470 BP | 81 | 4 / 1,378 (0.3%) | 1 / 448 (0.2%) | Ordinary (no D) | Llorente 2015 / Lipson 2022 (`PRJEB49291` / `ERR7720082`) |
| **Shum Laka I10874** | Shum Laka, Cameroon | ~3,135 BP | 28 | 1 / 133 (0.7%) | 0 / 8 (0.0%) | Ordinary (no D) | Lipson 2020/2022 (`PRJEB49291` / `ERR7720088`) |
| **Shum Laka I10873** | Shum Laka, Cameroon | ~3,097 BP | 43 | 0 / 178 (0.0%) | 0 / 19 (0.0%) | Ordinary (no D) | Lipson 2020/2022 (`PRJEB49291` / `ERR7720087`) |
| **Kerkouene Punic (R11746)** | Tunisia (sub-Saharan outlier) | ~2,485 BP | 59 | 0 / 103 (0.0%) | 0 / 39 (0.0%) | Ordinary (no D) | Moots 2023 (`PRJEB49419` / `ERR9539085`) |
| **Doonside (doo001)** | KwaZulu-Natal, S. Africa | ~2,039 BP | 1 | 0 / 1 (0.0%) | 0 / 0 | Unclear (too few reads) | Schlebusch 2017 (`PRJEB22660` / `ERR2126372`) |
| **South Africa I9028** | Western Cape, S. Africa | ~2,000 BP | 52 | 1 / 129 (0.8%) | 0 / 57 (0.0%) | Ordinary (no D) | Skoglund 2017 (`PRJEB21878` / `ERR2122253`) |
| **South Africa I9133** | Western Cape, S. Africa | ~2,000 BP | 75 | **82 / 110 (42.7%)** | **34 / 46 (42.5%)** | **D (one copy)** | Skoglund 2017 (`PRJEB21878` / `ERR2122255`) |
| **South Africa I9134** | Western Cape, S. Africa | ~1,200 BP | 36 | 0 / 58 (0.0%) | 0 / 16 (0.0%) | Ordinary (no D) | Skoglund 2017 (`PRJEB21878` / `ERR2122257`) |
| **Champagne Castle (cha001)** | Drakensberg, S. Africa | ~355 BP | 17 | **21 / 13 (61.8%)** | **8 / 3 (72.7%)** | **D (one copy)** | Schlebusch 2017 (`PRJEB22660` / `ERR2126379`) |

*(Previously checked in Stage Z1: Ballito Bay A ~1,888 BP = **D on both copies** [357/362 safe reads, 98.6%]; Ballito Bay B ~2,037 BP, Eland Cave ~491 BP, Newcastle ~435 BP, Mfongosi ~390 BP, Vaalkrans ~200 BP = all ordinary.)*

---

## Check 3 Details: Chagyrskaya 8 Neanderthal

Because MPI-EVA's `Chagyrskaya/VCF/chr10.noRB.vcf.gz` is plain gzip rather than BGZF, we streamed `chr10:66,424,408–66,458,668` directly from MPI-EVA's indexed realigned BAM (`https://cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/chr10.rh.bam` + `.bai`, Mafessoni et al. 2020, PNAS).

- **Coverage:** 13,788 reads (MAPQ >= 25, baseQ >= 20), mean depth **28.17x** (median 28.0x), **33,991 / 34,261 bp (99.2%)** covered at >= 10x.
- **83 D-tagging markers:** **83/83 homozygous ordinary**, **0/83 D** (all 83 sites: 18 D / 2,313 ordinary / 11 other = 0.77% D; 30 damage-safe transversion sites: **0 D / 829 ordinary / 10 other = 0.00% D**).
- **New-mutation sharing (exact Stage Z6 mask, `L_call = 20,626` full / `12,654` core):**
  - Shared (African D + Altai Denisovan) new mutations present in Chagyrskaya: **0 / 17** (full) and **0 / 14** (core).
  - Private African D new mutations present in Chagyrskaya: **0 / 6** (full) and **0 / 3** (core).
  - Ordinary African new mutations shared with Chagyrskaya: **27 / 28** (full) and **23 / 24** (core) — matching all three Neanderthals (**27 / 28** full, **23 / 24** core).
- **Calibrated clock splits (full 34.3 kb / clean 19.3-kb core):**
  - Chagyrskaya vs. Vindija: **403k / 254k**; Chagyrskaya vs. Altai: **407k / 289k**.
  - Ordinary Africa vs. Chagyrskaya: **1.41M / 1.11M**.
  - African D vs. Chagyrskaya: **4.30M / 4.79M**; Altai Denisovan vs. Chagyrskaya: **5.49M / 5.14M**.

## Sources & Downloads
- gnomAD HGDP+1KG v3.1.2 phased haplotypes (GRCh38; Koenig et al. 2024; Bergström et al. 2020); Ensembl REST 4-ape EPO alignment and gene overlap API; UCSC hg38 `genomicSuperDups.txt.gz` & `gap.txt.gz`.
- MPI-EVA open archaic genomes: Altai Denisovan & Altai Neanderthal (Prüfer et al. 2014, *Nature*), Vindija 33.19 (Prüfer et al. 2017, *Science*), Chagyrskaya 8 (Mafessoni et al. 2020, *PNAS*, `cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/chr10.rh.bam`).
- ENA open ancient African BAMs: Lipson et al. 2020 (*Nature*) & 2022 (*Nature*, `PRJEB49291`); Llorente et al. 2015 (*Science*); Skoglund et al. 2017 (*Cell*, `PRJEB21878`); Schlebusch et al. 2017 (*Science*, `PRJEB22660`); Simões et al. 2023 (*Nature*, `PRJEB59008`); Moots et al. 2023 (*Nat Ecol Evol*, `PRJEB49419`).
- **Exact bytes downloaded in Stage Z9:** `1,108,393,148 bytes` (**1.11 GB**; cumulative project total ~**53.5 GB** / 75 GB cap; all scratch files deleted).
