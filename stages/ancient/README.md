# Hypothesis 2 (UNTESTED): ancient-DNA check with Ballito Bay A (16 Dec 2026, ET)
**UNTESTED HYPOTHESIS work. Nothing here is a finding.** One ancient hunter-gatherer genome plus one Iron Age control, a marker-sharing proxy, not a formal admixture-dating method.

## VERDICT (one line)
**Present, not reduced:** Ballito Bay A (~2,000 years old, Khoe-San-related, before farmer admixture in South Africa) carries the Africa-specific alleles inside the D&S West-African archaic windows at 1.14x (95% CI 0.90-1.45) the rate of frequency-matched alleles elsewhere in its genome. So there is no sign that these markers arrived in West Africans only after their lineage split from the Khoe-San-related lineage. The same holds for TRACE's all-human and Yoruba-only tracts.

## Question
If the West-Africa-only archaic/ghost signal (Durvasula & Sankararaman 2020) came from a mixing event confined to West Africans after their lineage split from southern African hunter-gatherers, then a pre-farmer southern African genome should be **missing** the African-specific alleles in those tracts, compared with matched alleles elsewhere. If the alleles are present at the background rate, they are either older than that split or spread between the lineages by later gene flow.

## Data (all open access, streamed by HTTP range request; no whole files downloaded)
- **Ballito Bay A**, baa001-dr BAM (hs37d5; 32.1 GB file; mean depth 12.7x at test sites). **Iron Age farmer control**, Mfongosi mfo001-dr BAM (15.7 GB file; 6.7x at test sites; the sample is a female about 300-450 years old: calibrated 448-308 cal BP per Table 1 of Schlebusch et al. 2017, radiocarbon 360 +/- 30 BP = 1483-1644 cal CE per the AADR-derived record at exploreyourdna.com/sample/south-africa/mfo001; the paper's abstract gives 300-500 years for the four Iron Age farmers; added 16 Dec 2026, previously no age was stated here). ENA PRJEB22660 (runs ERR2126376, ERR2126382), Schlebusch et al. 2017 Science 358:652-655, doi:10.1126/science.aao6266. ENA open data.
- **1000 Genomes phase 3 sites VCF v5c** (super-population derived-allele frequencies and ancestral allele AA), 1000 Genomes Project Consortium 2015 Nature 526:68-74, doi:10.1038/nature15393. Open/free use.
- **Tract sets** from ../checkpoint4/sets_hg19.json: S = TRACE tracts shared by all populations (Zhang et al. 2026 Science 393:eaef8874, doi:10.1126/science.aef8874; Zenodo 10.5281/zenodo.19685110, CC-BY-4.0, lifted to hg19); W = D&S YRI archaic windows with archaic frequency >=10%, minus S (Durvasula & Sankararaman 2020 Sci Adv 6:eaax5097, doi:10.1126/sciadv.aax5097; github.com/sriramlab/afr_archaic_maps); T = TRACE Yoruba-only tracts >=2%, minus S and W; R = random rest-of-genome windows.
- Coverage: a **budget stop** at about 7 GB left 2,522 of 3,106 merged regions done (140.5 of 172.1 Mb). Remaining regions were processed in random order after 14:36 ET, so the subset is effectively random (the first 1,473 were in chromosome order).

## Method (free local Python; fetch_pileup.py, analyze.py, plot.py)
1. For each region: biallelic SNPs with a 1000G ancestral allele, **transversions only** (removes C>T/G>A ancient-DNA damage).
2. Reads: MAPQ>=30, base quality>=30, no duplicates, secondary, QC-fail or unmapped reads. **Pseudo-haploid**: one random read per site (sites with ancestral or derived base).
3. Marker classes. Primary: "Africa-specific" derived alleles, >=5% in 1000G AFR and 0 in EUR, EAS and SAS. Also >=20% AFR, and all common derived alleles (AFR 5-95%).
4. Statistics per sample and set: carry rate (share of sites where the drawn read is derived); O/E = carry rate / mean 1000G AFR frequency; **ratio vs matched rest** = carry rate / the rate predicted from R sites in the same AFR-frequency bins (0.05-0.1, 0.1-0.2, 0.2-0.4, >0.4). 95% CIs and two-sided p from **2,000 paired block bootstraps** over 5-Mb blocks.

## Results (primary class: Africa-specific derived transversions)
| sample | set | sites | carry rate (95% CI) | O/E vs 1000G AFR | ratio vs matched rest (95% CI) | p |
|---|---|---|---|---|---|---|
| Ballito Bay A | S TRACE all-human | 4,475 | 0.065 (0.053-0.076) | 0.72 (0.59-0.84) | 1.07 (0.83-1.34) | 0.61 |
| Ballito Bay A | W D&S West-African | 9,118 | 0.076 (0.063-0.091) | 0.74 (0.61-0.87) | **1.14 (0.90-1.45)** | 0.29 |
| Ballito Bay A | T TRACE Yoruba-only | 6,811 | 0.057 (0.049-0.065) | 0.63 (0.54-0.72) | 0.92 (0.74-1.16) | 0.44 |
| Ballito Bay A | R rest | 5,442 | 0.063 (0.053-0.074) | 0.68 (0.57-0.80) | 1 | - |
| Iron Age Mfongosi | S | 4,460 | 0.094 | 1.04 (0.88-1.23) | 1.15 (0.91-1.47) | 0.25 |
| Iron Age Mfongosi | W | 9,079 | 0.101 | 0.98 (0.86-1.10) | 1.08 (0.87-1.34) | 0.50 |
| Iron Age Mfongosi | T | 6,779 | 0.080 | 0.89 (0.77-1.01) | 0.97 (0.79-1.22) | 0.77 |
| Iron Age Mfongosi | R | 5,429 | 0.085 | 0.92 (0.77-1.10) | 1 | - |

- **Sanity check:** Ballito Bay A carries Africa-specific alleles at about 0.68-0.74 of the 1000G African frequency in every set, and the West-African-related Iron Age farmer at about 0.9-1.0. That fits their known ancestry and shows the pipeline behaves as expected.
- **All common derived alleles** (about 35,000-47,000 sites per set): W is slightly higher than rest in both genomes (Ballito 1.054, 1.027-1.083; Mfongosi 1.028, 1.005-1.052). That is a small excess, not a depletion. It is probably due to how the D&S windows were selected (high-diversity, high-frequency regions), but this was not tested.
- In the >=20% Africa-specific class, sites are few (94-565 per set) and every CI includes 1.

## Interpretation and caveats
- The test can't see a depletion smaller than about 10% (the lower CI is 0.90). Most alleles in these windows are probably ordinary African variants, not archaic ones, which dilutes any signal. So a modest West-Africa-only contribution is **not ruled out**.
- Ballito Bay A represents the Khoe-San-related lineage, not West Africans. "Present" fits markers older than that lineage split (estimated by Schlebusch et al. 2017 at about 350,000-260,000 years ago for the first modern-human population divergence; corrected 16 Dec 2026 from a memory figure of 200,000-300,000), or markers shared through old gene flow. It doesn't date the ghost mixing itself.
- These are 1000G Africans (YRI, LWK, GWD, MSL, ESN, ASW, ACB), not YRI alone. Population-level frequencies come from the sites file because the per-sample genotypes were too big to stream again.
- Only one deep ancient genome is used. Shum Laka WGS has no index (not streamable), and Mota is FASTQ only (see ../ai-studio/summary.md).
- Together with checkpoints 3-4: the West African "ghost-like" signal still looks old and widespread, not a recent, West-Africa-only addition. This is still an untested hypothesis.

## Streaming and files
- Streamed this step: **7.04 GB** (indexes 0.02 GB, test 0.02 GB, regions about 7.0 GB). The budget guard was 6.6 GB, but downloads already in progress pushed it 0.04 GB past the 7.0 GB target. Project total about 14.69 GB of the 15 GB allowance.
- Kept: common.py, step0_estimate.py, fetch_pileup.py, analyze.py, plot.py, results.json, plotdata.json, ancient_markers_plot.png, fetch logs. Deleted: scratch/ (per-region pileups, BAM indexes, sites index). No venv was needed (system numpy, scipy, matplotlib).


## Correction log (16 Dec 2026, ET)
- Two background figures first written from memory were checked against Schlebusch et al. 2017 (Science 358:652-655, doi:10.1126/science.aao6266; title and abstract read via Crossref/PubMed): (1) first modern-human population divergence = 350,000-260,000 years ago (README previously said roughly 200,000-300,000 years or more: wrong, now fixed); (2) Iron Age farmers are 300-500 years old, Mfongosi 448-308 cal BP (now added). Ballito Bay A ~2,000 years old and Khoe-San-related: confirmed by the abstract. Backup of the old text: README.md.bak-pre-neon-review.
