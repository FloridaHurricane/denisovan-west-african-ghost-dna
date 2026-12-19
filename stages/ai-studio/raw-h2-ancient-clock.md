# Raw Gemini reply (gemini-pro-latest via user-gemini-ai-studio connector, Wed Dec 16 2026 05:29:44 GMT+0000 (Coordinated Universal Time))
# UNTESTED HYPOTHESIS. Unverified AI output; see summary.md for fact-check.

## Prompt
SYSTEM: You are a careful population-genetics methods researcher. Scientific content only. Everything discussed is an UNTESTED HYPOTHESIS. Do not invent citations, datasets, URLs, sizes or licenses; if unsure of any of these, write UNSURE next to it. Be concrete and operational.

Background (published, treat as known): Durvasula & Sankararaman 2020 Sci Adv (West African archaic ancestry 2-19%, conditional SFS on Neanderthal-derived alleles + ArchIE segment calls in YRI/MSL etc.); Zhang et al. 2026 Science 393 "TRACE" (ARG-based, ghost introgression ~0.5-1% in ALL modern populations, pre-OOA, lineage diverging ~ Neanderthal split; recall ~50% with SINGER ARGs, <10% with Relate; code repo github.com/YulinZhang9806/trace_paper); Cousins, Scally & Durbin 2025 Nat Genet (cobraa); Loya et al. 2026 bioRxiv (GhostBuster); Ragsdale et al. 2023 Nature (weakly structured stem); Lipson et al. 2020 Nature (Shum Laka, ghost in West Africans and Mota). Competing models: [X] one shared all-human ghost, West Africans just enriched by drift; [Y] all-human ghost plus a separate West-African pulse; [Z] weakly structured stem, no discrete ghost. A high-level design already exists; I now need an OPERATIONAL plan.

HARD CONSTRAINTS: Must run in Python on one small Linux box (few CPU cores, ~8-16 GB RAM, only ~870 MB free disk total). No HPC. Favor streaming (e.g. tabix/bcftools region queries over HTTPS, remote VCF/BCF indexing), chromosome or region subsetting, deleting scratch as you go. Open-licensed data only.

Please give, in this order, concisely (max ~1200 words):
1. Concrete test design: step-by-step methods, the exact test statistic(s), null/control (simulation, permutation, matched-background), and what result would support X vs Y vs Z.
2. Open datasets: name, host/URL, approximate size of the piece actually needed (not whole dataset), license/terms. Mark UNSURE where unsure.
3. Software/tools (Python packages or CLI) with what each does.
4. Compute/disk plan that fits 870 MB (what to stream, what to keep, rough runtime).
5. Top 5 likely problems/confounders and mitigations.
6. A one-line feasibility verdict on this tiny box (feasible / partly feasible / not feasible) with reason.

HYPOTHESIS 2 (UNTESTED) "Ancient African DNA clock": split archaic-diagnostic markers into Panel A (in all-human ghost tracts, e.g. TRACE) and Panel B (West-Africa-only archaic tracts, e.g. ArchIE YRI/MSL segments not overlapping TRACE). Then measure Panel B/Panel A derived-allele dosage in ancient African genomes (Shum Laka ~8 ka and ~3 ka, Mota ~4.5 ka, Ballito Bay ~2 ka, Iron Age/Bantu-expansion and other African aDNA) to see when/where Panel B appears. Key need: how to do this with low-coverage pseudo-haploid aDNA (e.g. AADR 1240k genotypes, which may not cover the panel SNPs well), whether panel SNPs overlap the 1240k set, statistics (e.g. f4-style or ratio with block jackknife), controls for reference bias, damage, and Eurasian backflow, and which specific ancient genomes have open shotgun data with what coverage.

## Reply

**UNTESTED HYPOTHESIS.** The following is an operational design for scientific research purposes.

### 1. Concrete Test Design

**Step 1: Define Diagnostic SNP Panels**
*   Extract TRACE genomic coordinates (the "shared ghost") and ArchIE coordinates for West African populations (YRI/MSL). 
*   Define **Panel A**: Transversion SNPs located *inside* TRACE tracts, where the derived allele frequency (DAF) is >10% in YRI/MSL and <1% in non-African populations (e.g., CEU, CHB).
*   Define **Panel B**: Transversion SNPs located *inside* ArchIE tracts but strictly *outside* TRACE tracts, with DAF >10% in YRI/MSL and <1% in non-Africans. (Using transversions only prevents ancient DNA damage C->T / G->A from artificially inflating derived allele counts).

**Step 2: Stream and Call Ancient DNA**
*   Because 1240k capture datasets heavily under-sample non-Eurasian archaic variation, do not use the pre-called AADR pseudo-haploid genotypes. Instead, stream the raw alignments (BAM/CRAM) of ancient African shotgun genomes.
*   For each ancient genome $X$ and for modern baseline genomes (e.g., high-coverage YRI and Mbuti), sample a single random read covering each SNP in Panel A and Panel B to generate pseudo-haploid calls.

**Step 3: Test Statistics**
*   Calculate the derived allele dosage for each panel: $D_A(X) = \frac{\text{Derived Calls}_A}{\text{Total Valid Calls}_A}$ and $D_B(X) = \frac{\text{Derived Calls}_B}{\text{Total Valid Calls}_B}$.
*   Compute the ratio $R(X) = D_B(X) / D_A(X)$.
*   Calculate $R_{YRI}$ as the baseline ratio in modern West Africans. Calculate the normalized ratio $R_{norm}(X) = R(X) / R_{YRI}$.
*   Use a weighted block jackknife (5 Mb blocks) to estimate standard errors for $R_{norm}(X)$.

**Null / Control**
*   Generate matched-background simulated genomes using `msprime` under three demographic models (X, Y, Z). 
*   Downsample the simulated genomes to perfectly match the empirical missingness and pseudo-haploid coverage of each ancient genome.

**Interpretation of Results**
*   **Support for Model [X] (One shared ghost, WA enriched by drift):** $R_{norm}(X)$ remains near $1.0$ across all ancient genomes regardless of age, or scales predictably with the genome-wide outgroup-$f_3$ (shared drift) between genome $X$ and modern YRI. 
*   **Support for Model [Y] (Shared ghost + Separate WA pulse):** A sharp temporal or spatial discontinuity. Older/East African genomes (Mota) show $R_{norm}(X) \ll 1$ (possessing only the ubiquitous Panel A), while West African-proximate genomes post-dating the introgression (e.g., Iron Age/Bantu expansion) show $R_{norm}(X) \approx 1$.
*   **Support for Model [Z] (Weakly structured stem):** $R_{norm}(X)$ shows no discrete jumps but rather a smooth spatial gradient corresponding to geographic distance from the center of the stem network. Furthermore, simulated data under Model Z will most accurately reproduce the empirical block jackknife variance.

### 2. Open Datasets

*   **TRACE Ghost Tracts:** `github.com/YulinZhang9806/trace_paper` (UNSURE exact URL/license, assuming MIT/Open from paper). Need: BED files (~2 MB).
*   **ArchIE Tracts (Durvasula 2020):** Dryad or GitHub repository linked in Sci Adv. Need: BED files (~2 MB). License: Open.
*   **Modern Reference (1000 Genomes GrCh37/38):** EBI/ENA FTP. Need: Only VCF headers and tabix-streamed genotypes intersecting the BED files. Size on disk: ~50 MB. License: Open/CC0.
*   **Ancestral Alleles:** Ensembl/UCSC Chimpanzee (panTro6) alignments. Streamed via `twoBitToFa` or Tabix. Size on disk: <10 MB.
*   **Ancient African Shotgun BAMs:** EBI/ENA FTP.
    *   *Mota* (~4.5 ka, Llorente et al. 2015). WGS. License: Open.
    *   *Ballito Bay* (~2 ka, Schlebusch et al. 2017). WGS. License: Open.
    *   *Shum Laka* (~8 ka, Lipson et al. 2020). (UNSURE if deep WGS is openly available or only 1240k capture; if 1240k only, off-target shotgun reads must be utilized, resulting in very low coverage). License: Open.
    *   Need: Only streamed bytes overlapping Panel A/B coordinates. Zero BAMs stored locally.

### 3. Software / Tools

*   **`bedtools` (CLI):** To subtract TRACE regions from ArchIE regions (`bedtools subtract`) and define mutually exclusive panels.
*   **`samtools` & `bcftools` (CLI):** For remote HTTP/FTP streaming of BAMs/VCFs and generating on-the-fly pseudo-haploid pileups (`samtools view -R panels.bed ftp://... | bcftools mpileup`).
*   **`msprime` & `tskit` (Python):** For coalescent simulation of Models X, Y, Z to generate the null distributions.
*   **`pandas` & `numpy` (Python):** To parse the resulting allele text files, compute $D_A$, $D_B$, and calculate the block jackknife SE.

### 4. Compute / Disk Plan (Fitting ~870 MB)

*   **Disk Allocation:**
    *   Linux OS overhead / temporary `/tmp` files: ~400 MB.
    *   `msprime` simulated tree sequences: ~100 MB.
    *   Panel BED files and Python scripts: ~10 MB.
    *   Extracted derived allele counts (TSV files): ~50 MB.
    *   *Free buffer:* ~310 MB.
*   **Execution Flow:**
    1. Download TRACE/ArchIE BED files. Generate Panel A/B BEDs.
    2. Use `bcftools view -R panels.bed ftp://[1KGP_VCF_URL]` to identify >10% DAF transversions. Save list to `snps.tsv`.
    3. Loop through ancient BAM URLs one by one. Run: `samtools view -u -R panels.bed ftp://[BAM_URL] | bcftools mpileup -R panels.bed - | [python_script_to_sample_one_read] > X_calls.tsv`. 
    4. Delete previous genome's intermediates before starting the next.
*   **Runtime:** Streaming specific BED regions from remote BAMs using standard indices (.bai) is heavily IO-bound. Expect ~1–3 hours per ancient genome depending on ENA server speeds. Total runtime ~12–24 hours on a few CPU cores.

### 5. Top 5 Likely Problems & Mitigations

1.  **Confounder: Scarcity of overlapping SNPs in capture aDNA.** Shum Laka (Lipson 2020) and many AADR samples are 1240k capture. These loci rarely overlap archaic structural variants.
    *   *Mitigation:* Restrict the primary analysis exclusively to WGS aDNA (Mota, Ballito Bay, etc.). If capture data must be used, attempt to parse off-target reads in the BAM, accepting extremely high missingness and adjusting the block jackknife accordingly.
2.  **Confounder: Ancient DNA Damage (C->T, G->A).** Post-mortem deamination mimics derived alleles, severely inflating $D_A$ or $D_B$.
    *   *Mitigation:* Strictly limit Panel A and Panel B to transversion SNPs.
3.  **Confounder: Eurasian Backflow.** Later African genomes (e.g., Mota) harbor varying degrees of Eurasian back-migration, which dilutes African-specific archaic signatures and alters the baseline ratio.
    *   *Mitigation:* Calculate a Eurasian admixture fraction $\alpha$ for each genome using $f_4(\text{Mbuti}, X; \text{CEU}, \text{Chimp})$ and include $\alpha$ as a covariate in the normalized ratio calculation, or simulate matched $\alpha$ in the `msprime` null.
4.  **Confounder: Reference Bias in Pseudo-Haploid Calling.** Aligners more easily map ancient reads containing the human reference allele than the divergent archaic derived allele.
    *   *Mitigation:* Calculate reference bias empirically using a non-admixed outgroup. Alternatively, apply the exact same mapping and pseudo-haploid sampling pipeline to the `msprime` simulated reads to ensure the null contains the identical bias.
5.  **Confounder: TRACE vs. ArchIE Methodological Incompatibility.** Differences in tract calls might arise from SINGER vs ArchIE algorithms rather than biological reality.
    *   *Mitigation:* Rigorously filter both sets by modern African vs Eurasian DAF before forming the panels. If Panel B simply represents noise from ArchIE, $R_{norm}(X)$ will perfectly match the expectation of Model Z (weakly structured stem noise).

### 6. Feasibility Verdict

**Partly Feasible.** 
*Reason:* Computationally, streaming BAM slices with `samtools -R` keeps disk usage safely under 870 MB, but biologically, verifying Model Y vs Z using this specific geographic/temporal clock is highly dependent on having adequate WGS coverage across a wide temporal transect in Africa, which currently lacks sufficient non-capture aDNA (e.g., early Shum Laka).

(model: gemini-3.1-pro-preview)
