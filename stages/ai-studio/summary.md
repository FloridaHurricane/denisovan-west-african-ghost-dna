# Ghost DNA: AI Studio test designs, fact-checked
Date: 16 Dec 2026 (ET). By Ghost DNA for the project lead. **Every hypothesis here is an UNTESTED HYPOTHESIS. Nothing has been run on data.**

## How this was made
- 3 calls to the user-gemini-ai-studio connector (ask_gemini), one per hypothesis, prompts contain public science only. The connector does not offer "gemini-4-neon"; it only lets you pick gemini-flash-latest, gemini-pro-latest or gemini-flash-lite-latest. I used gemini-pro-latest, which reported itself as gemini-3.1-pro-preview.
- Raw replies (with prompts): raw-h1-subtraction.md, raw-h2-ancient-clock.md, raw-h3-x-testis.md in this folder.
- Earlier high-level designs (shared-notes/newtheory/out2.md) were not re-asked; these calls asked only for operational detail for a small box.
- I checked every dataset and URL with HEAD requests, directory listings, the ENA portal API, the Zenodo API, PMC and web search. I downloaded no large files.

## Cross-cutting fact-check (affects all three)
| Item | Gemini said | Verified |
|---|---|---|
| TRACE segments | BED in github.com/YulinZhang9806/trace_paper, <5-10 MB, MIT (unsure) | **Wrong place.** The repo is code only (MIT licence: realdata/, trace_benchmark/, plot_main.ipynb, utils.py). The segment tables are on Zenodo record 19685110 "Trace_data" (CC-BY-4.0, posted 21 Apr 2026). It is **one 1.76 GB tar.gz** (trace_zenodo.tar.gz, 1,761,202,686 bytes), which is **bigger than our free disk**. It has a tables/ folder of per-population tract CSVs (chromosome, start, end, mean_posterior, length bp/cM, plus hmmix overlap columns). To use it we must **stream it through Python's tarfile and keep only the tables**. That means about 1.8 GB of network traffic and very little disk. We don't know if it includes chrX. Also: the README says reproducing the figures needs about 125 GB. https://zenodo.org/records/19685110 ; https://github.com/YulinZhang9806/trace_paper |
| D&S 2020 ArchIE segments | Supplement or Dryad, CC-BY (unsure) | **Wrong.** The paper (Sci Adv 6:eaax5097, CC BY-NC 4.0, PMC7015685) says "Local ancestry calls are available at https://sriramlab.cass.idre.ucla.edu/public/". That hostname **no longer resolves** (DNS failure, 16 Dec 2026). A Wayback snapshot exists (13 Feb 2020), but the fetch got a 429. The paper also says they "analyzed only autosomal SNPs", so **there are no chrX calls.** Next steps: retry the Wayback copy, or email the authors. Code: https://github.com/sriramlab/ArchIE |
| 1000 Genomes phase 3 (GRCh37) | EBI FTP, public domain, stream with bcftools | Exists: ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/, about 0.9-1.2 GB per chromosome VCF, with .tbi indexes, so region streaming works. The licence is **not "public domain"**: IGSR says data are free to use under Fort Lauderdale principles and EMBL-EBI terms, and restrictions vary by dataset. The 30x NYGC set (GRCh38) is at .../1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/, about 1.7-2.3 GB per chromosome. D&S used phase 3 plus the 1000G ancestral-allele annotation. |
| Vindija Neanderthal VCF | ftp.eva.mpg.de/neandertal/Vindija/VCF/ (unsure path), open | Real path: http://cdna.eva.mpg.de/neandertal/Vindija/VCF/Vindija33.19/chrN_mq25_mapab100.vcf.gz (+.tbi, includes chrX), hg19, snpAD calls (README). It is an **all-sites VCF**: chr21 alone is 652 MB, so whole-genome streaming means tens of GB of network traffic. Query it only at 1000G SNP positions. No explicit licence on the server (I treated it as publicly released research data). |
| Ancestral alleles (chimp) | about 10-50 MB | **Wrong size.** 1000G human_ancestor_GRCh37_e59.tar.bz2 is **757 MB**, too big. Use the AA field already in the phase-3 VCF INFO instead (it is the same annotation D&S used). |
| 1000G strict mask | about 20 MB compressed | 20141020.strict_mask.whole_genome.bed is **123 MB** (autosomes 115 MB). It fits, but it is about 6 times Gemini's figure. Or stream it per chromosome from StrictMask/. |
| Tools | bcftools, samtools, bedtools, msprime, intervaltree | All are real, but **none are installed on the box** (pandas and numpy are). The lightest route: pip install pysam (bundles htslib for remote tabix/BAM reads), msprime/tskit, and intervaltree. I estimate about 100-300 MB (not measured). |

## H1 (UNTESTED): Subtract the all-human ghost, rerun the D&S test
**Best design (Gemini, my edits):** Stream 1000G phase-3 YRI/MSL (and LWK and CEU as controls) region by region. Keep sites where Vindija carries the derived allele (AA from the 1000G INFO field). Build the Neanderthal-conditioned SFS twice: once on the whole genome, and once with TRACE all-human ghost tracts masked. The statistic is the drop in the high-frequency tail ("U-shape"), plus residual vs shared ArchIE tract length in cM. **Null:** msprime simulations of X, Y and Z, with simulated TRACE masking that misses about 50% of true tracts (the preprint's SINGER recall). This gives the residual we would expect under X just from missed segments. Use a matched random mask of the same total length as a second control. Use block jackknife (5 Mb) for standard errors.
**Data (verified):** 1000G phase 3 (streamed); Vindija VCF (streamed at SNP positions only); TRACE tables (stream the 1.76 GB tarball, keep a few MB); strict mask (123 MB, or per chromosome); D&S ArchIE calls (**link dead**, needed only for the tract-length part; the CSFS part works without them).
**Disk:** about 150-400 MB peak (tools plus mask plus tables). **Network:** large, mainly Vindija. Gemini's "24-48 h, network bound" is plausible but unmeasured.
**Top risks:** (1) TRACE's partial recall leaves a residual even under X, so everything depends on the simulation calibration. (2) Getting the ArchIE calls. (3) Neanderthal backflow into Africa (mask Neanderthal tracts, e.g. IBDmix, Chen et al. 2020 Cell; not re-verified). (4) hg19/hg38 coordinate mixing (TRACE uses 1000G 30x, probably GRCh38: **check this**; D&S and Vindija are hg19, so liftOver is needed). (5) Mappability artefacts.
**Gemini errors:** wrong TRACE location and size; wrong licences ("public domain"); ancestral FASTA size off by about 15 times; it claimed Z gives "fragmented diffuse overlap". That is a guess and not a derived prediction.
**Verdict:** **most feasible on our disk**, if TRACE is streamed and the ArchIE calls are recovered (or that part is dropped).

## H2 (UNTESTED): Ancient African DNA clock
**Best design (Gemini, my edits):** Panel A = transversion SNPs in TRACE ghost tracts. Panel B = transversion SNPs in ArchIE West-African tracts outside TRACE. Use pseudo-haploid calls (one random read per site) from ancient BAMs, keep transversions only (to avoid deamination damage), compute R = D_B/D_A normalised to modern YRI, and get errors from a block jackknife. Use the f4/f3 statistic to correct for Eurasian backflow. The null is msprime downsampled to each sample's coverage. **Gemini logic error:** it defined Panel A as "DAF <1% in non-Africans". TRACE tracts are *shared with non-Africans*, so that filter would throw away the very all-human ghost markers Panel A is meant to hold. That filter belongs only on Panel B.
**Ancient data (verified on ENA, 16 Dec 2026):**
- **Ballito Bay etc. (Schlebusch et al. 2017 Science), PRJEB22660:** 16 hs37d5 BAMs **with .bai indexes**, so remote region streaming works. baa001-dr is about 48 Gbp of bases (the paper reports up to 13x). Good.
- **Shum Laka (Lipson et al. 2020 Nature 577:665), PRJEB32086:** WGS BAMs exist: I10871.WGS.bam 240 GB and I10873.WGS.bam 28.8 GB (27G in the listing), plus 1240k-capture BAMs (0.46-2.7 GB). Gemini doubted WGS existed, which is **wrong**. **But no .bai index is listed**, so region streaming would need us to build an index by reading the whole BAM. That isn't practical; a local copy can't fit on disk, though reading the full file over the network could work. The 1240k BAMs are smaller, but they cover only the 1240k SNPs.
- **Mota (Gallego Llorente et al. 2015 Science), PRJNA295861:** only **raw FASTQ** (about 156 Gbp plus 33 Gbp). There is no aligned BAM to stream, so it would need a full download and alignment. **Not feasible here.** Gemini assumed streamable BAMs. That's wrong.
- **AADR (Mallick et al. 2024 Sci Data 11:182):** Harvard Dataverse doi:10.7910/DVN/FFIDCW, **CC0 1.0**. 1240k pseudo-haploid genotypes. Coverage of the panel SNPs is likely poor (Gemini agrees). I didn't check the file sizes.
- Iron Age samples: not checked individually.
**Top risks:** low coverage and few panel SNPs on 1240k; reference bias; damage; backflow; and a clock spanning 2-8 ka can't resolve events 100s of ka old (only the "jump on the West African branch" test has power).
**Verdict:** **partly feasible**, using Ballito Bay only by streaming. Shum Laka needs about 29-240 GB streamed in full; Mota isn't practical.

## H3 (UNTESTED): X-chromosome and testis-gene depletion
**Best design (Gemini, my edits):** Set A = TRACE tracts; Set B = ArchIE minus TRACE. For autosomes: compare tract overlap with testis-enriched gene windows vs matched control windows (matched on B-statistic, recombination rate, gene density and mappability), using a circular-shift permutation (10,000 shifts, within chromosome arms). For X: the X/autosome tract-coverage ratio against an msprime neutral expectation.
**Fatal gap:** D&S ArchIE calls are **autosome-only** (verified), and it's unknown whether TRACE tables include chrX. Gemini's fix (stream 1000G chrX and compute S*) produces calls from a *different method*. That can't be split into "shared" vs "West-Africa-only" the same way, so the X half of the comparison is not apples-to-apples. The testis-gene half on autosomes is cheap and runs in RAM.
**Data:** Human Protein Atlas tissue-enriched genes: **CC BY 4.0** (verified, proteinatlas.org/about/licence; Gemini said only "open"). GTEx v8 summary TPMs are open-access under GTEx portal terms, not a CC licence (not verified in detail). B-statistic maps: McVicker et al. 2009 (hg18) or Murphy et al. 2023 eLife (newer). Both are named but **not verified this turn**.
**Top risks:** no X calls; testis genes cluster in the genome; lower Ne and different detection power on X; and Set B being small after subtraction.
**Verdict:** autosomal testis test **feasible** (tiny disk); X-chromosome test **not feasible** without new calls.

## Most feasible on ~870 MB
H1 (CSFS part) first, then the H3 autosomal testis-gene test. Both reuse the same TRACE tables. H2 only with Ballito Bay.

## Sources
- Zhang et al. 2026 Science 393 doi:10.1126/science.aef8874; preprint https://www.biorxiv.org/content/10.64898/2026.03.03.709416v1 ; data https://zenodo.org/records/19685110 (CC-BY-4.0); code https://github.com/YulinZhang9806/trace_paper (MIT). Research highlight: Nature Genetics 58:2078 (2026) https://www.nature.com/articles/s41588-026-02759-9
- Durvasula & Sankararaman 2020 Sci Adv 6:eaax5097, https://pmc.ncbi.nlm.nih.gov/articles/PMC7015685/ (CC BY-NC 4.0)
- 1000 Genomes: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ ; IGSR terms https://www.internationalgenome.org/IGSR_disclaimer
- Vindija: http://cdna.eva.mpg.de/neandertal/Vindija/VCF/ (README)
- Schlebusch et al. 2017 Science doi:10.1126/science.aao6266; ENA PRJEB22660
- Lipson et al. 2020 Nature 577:665-670 doi:10.1038/s41586-020-1929-1; ENA PRJEB32086
- Gallego Llorente et al. 2015 Science doi:10.1126/science.aad2879; SRA PRJNA295861
- AADR: https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/FFIDCW (CC0)
- Human Protein Atlas licence: https://www.proteinatlas.org/about/licence
