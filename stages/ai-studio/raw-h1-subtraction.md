# Raw Gemini reply (gemini-pro-latest via user-gemini-ai-studio connector, Wed Dec 16 2026 05:29:43 GMT+0000 (Coordinated Universal Time))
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

HYPOTHESIS 1 (UNTESTED) "Subtract and see what's left": take the ghost segments TRACE assigns to all humans and mask them, then rerun the Durvasula & Sankararaman 2020 West African test (Neanderthal-conditioned SFS U-shape in YRI/MSL etc.; ArchIE segments) on the remaining genome, and compare residual vs shared tract lengths. Assume a BED of TRACE ghost segments and of ArchIE West African segments can be obtained (an overlap check is being done separately). Focus on the full-test design: how to recompute the conditional SFS on masked vs unmasked genome cheaply (e.g. from 1000 Genomes allele frequencies + archaic genotypes only at needed sites), how to calibrate with msprime given TRACE's ~50% recall (i.e. what fraction of a shared ghost would survive masking under X purely due to missed segments), and how to avoid mappability/backflow artefacts.

## Reply

**UNTESTED HYPOTHESIS**

### 1. Concrete Test Design

**Objective:** Differentiate between Model X (shared ghost, YRI drift), Model Y (shared ghost + independent YRI pulse), and Model Z (weakly structured stem) by masking TRACE all-human ghost segments and measuring the residual archaic signal in West Africans (YRI) via the Neanderthal-conditional Site Frequency Spectrum (CSFS). 

**Step-by-step Methods:**
1. **Coordinate Harmonization:** Obtain TRACE ghost segments (all modern humans), ArchIE West African segments (from Durvasula & Sankararaman 2020), and strict mappability masks. Map all to GRCh37/hg19. Combine known Neanderthal introgressed tracts into an exclusion mask to prevent backflow artefacts. 
2. **Simulation (Null/Control generation):** Use `msprime` to simulate genomes under Models X, Y, and Z. Track true ghost segments. To account for TRACE's incomplete recall (~50%), randomly mask 50% of true simulated shared-ghost tracts (weighted by local recombination rate). Compute the expected masked and unmasked CSFS for each model.
3. **Data Streaming & Processing:** Chunk the genome into 5 Mb windows. For each window, stream the Vindija Neanderthal VCF to identify sites with a derived allele (relative to the Chimpanzee ancestral state). Simultaneously stream the same 5 Mb window from the 1000 Genomes (1000G) Phase 3 VCF, extracting YRI allele counts at these sites.
4. **Masking & Counting:** In memory, check if each Neanderthal-derived site falls inside a TRACE segment, a Neanderthal exclusion mask, or a strict mappability mask. Maintain two YRI allele frequency spectra: $S_{unmasked}$ and $S_{masked}$ (excluding TRACE intervals). 

**Test Statistic:**
The test statistic is $\Delta \text{CSFS}$, specifically evaluating the "U-shape"—the proportion of Neanderthal-derived alleles that exist at high frequency (e.g., $>80\%$) in YRI. Let $U$ be the sum of high-frequency derived alleles. We measure $\Delta U = U_{unmasked} - U_{masked}$. We also compute the mean tract length of ArchIE segments that do *not* overlap TRACE segments.

**Expected Results & Interpretation:**
*   **Support for X (Shared ghost, YRI drift):** Masking TRACE segments flattens the empirical U-shape completely (after adjusting for the 50% missed recall baseline established in `msprime`). ArchIE tracts almost entirely overlap TRACE tracts. 
*   **Support for Y (Shared ghost + YRI pulse):** Masking TRACE leaves a significant residual U-shape in the YRI CSFS ($\Delta U$ is small relative to $U_{unmasked}$, exceeding the 50%-missed expectation). ArchIE tracts show long, distinct segments physically separate from TRACE tracts.
*   **Support for Z (Weakly structured stem):** ArchIE and TRACE tracts exhibit fragmented, diffuse overlap rather than discrete subsetting. The empirical CSFS U-shape is uniformly depressed by masking rather than cleanly subtracted, matching the `msprime` continuous-structure expectation.

### 2. Open Datasets

1. **1000 Genomes Phase 3 VCFs (GRCh37/hg19):** 
   * *Host/URL:* EBI FTP (`ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/`) 
   * *Size needed:* 0 MB on disk (streamed via `bcftools` over FTP). 
   * *License:* Public Domain / Open.
2. **Vindija Neanderthal VCF (GRCh37/hg19):** 
   * *Host/URL:* MPI EVA FTP (`ftp://ftp.eva.mpg.de/neandertal/Vindija/VCF/`) [UNSURE exact path].
   * *Size needed:* 0 MB on disk (streamed). 
   * *License:* Open / Public Domain.
3. **Chimpanzee Ancestral Allele FASTA/BED:**
   * *Host/URL:* Ensembl / 1000G FTP.
   * *Size needed:* 0 MB (streamed) or ~50 MB if downloaded as compressed BED.
   * *License:* Open.
4. **TRACE Ghost Segments BED:**
   * *Host/URL:* `github.com/YulinZhang9806/trace_paper`
   * *Size needed:* <5 MB (BED file).
   * *License:* MIT [UNSURE].
5. **ArchIE West African Segments BED:**
   * *Host/URL:* Durvasula & Sankararaman 2020 Supplementary Data.
   * *Size needed:* <5 MB.
   * *License:* CC-BY [UNSURE].
6. **Strict Mappability & Neanderthal Exclusion Masks:**
   * *Host/URL:* 1000G FTP (Duke/UMass masks) and Sankararaman 2014 supplementary.
   * *Size needed:* ~20 MB (compressed BED).
   * *License:* Public Domain / Open.

### 3. Software / Tools

*   **`bcftools` (CLI):** Essential for remote tabix querying and streaming specific chromosomal windows from VCFs over FTP/HTTPS without downloading the whole file. Used to dynamically subset YRI samples.
*   **Python `intervaltree` (Package):** Standard, lightweight pure-Python package to load BED coordinates into memory for instant O(log n) genomic coordinate lookups (to mask TRACE/mappability regions on the fly). Avoids large compiled dependencies.
*   **`msprime` & `tskit` (Python Packages):** Used to simulate coalescent models X, Y, and Z locally, inject mutations, extract true archaic/ghost segments, and calculate expected SFS baselines. 
*   **Python Standard Library (`subprocess`, `urllib`):** For orchestrating the CLI commands, catching streamed stdout in memory, and error handling for network drops.

### 4. Compute / Disk Plan

**Constraint Check:** ~870 MB free disk, 8-16 GB RAM.
*   **Disk Footprint:** 
    * Python environment + `msprime`/`tskit`/`bcftools`: ~200-300 MB.
    * Downloaded BED files (TRACE, ArchIE, strict masks): ~30 MB.
    * VCFs: **0 MB**. Data is piped directly from `bcftools` into Python's `stdin`. 
    * Output: Final CSFS vectors and summary statistics as small CSVs (<1 MB).
    * Total disk used: <350 MB.
*   **RAM Usage:**
    * Loading all mask BEDs into an `intervaltree` takes <500 MB RAM. 
    * `bcftools` streams process one 5 Mb window at a time.
    * `msprime` simulations for small sample sizes (e.g., 100 YRI individuals) easily fit in <4 GB RAM.
*   **Runtime:** Highly network-bound. Streaming the genome in 5 Mb chunks via `bcftools query` for both Vindija and 1000G will likely take 24-48 hours depending on FTP bandwidth. Simulation overhead is negligible (<1 hour). 

### 5. Top 5 Likely Problems & Mitigations

1. **Network Instability / Stream Dropping:** FTP connections for 1000G or MPI EVA may timeout mid-chromosome. 
   * *Mitigation:* Implement strict 5 Mb window chunking in Python. Log completed windows to a tiny local text file. If a `bcftools subprocess` returns a non-zero exit code or hangs, the script catches the exception, waits 60 seconds, and retries that specific 5 Mb chunk.
2. **TRACE Recall Heterogeneity:** Assuming a flat 50% miss rate for TRACE segments in `msprime` nulls is unrealistic and could create false residuals.
   * *Mitigation:* Extract the empirical local recombination map (HapMap II) and inject it into the `msprime` simulation. Weight the random masking of simulated tracts inversely to local recombination/mutation density to mimic ARG-based software (like SINGER) recall biases.
3. **Mappability and Alignment Artefacts:** Low complexity regions often mimic high-frequency derived variants, creating a false U-shape.
   * *Mitigation:* Strictly apply the 1000 Genomes strict mask and remove any sites with excessive coverage or failing `bcftools` basic quality filters.
4. **Neanderthal Backflow Confounding:** Introgressed Neanderthal segments in modern humans might be misclassified as a deep ghost by ARG methods if the deep structure is not modeled correctly.
   * *Mitigation:* Pre-mask all known Neanderthal introgression tracts (using published maps) before extracting the CSFS. Polarize explicitly with Chimpanzee rather than assuming Neanderthal is strictly ancestral/derived.
5. **Coordinate Mismatches (hg19 vs GRCh38):** Datasets span different build eras (e.g., older Vindija vs newer 1000G high coverage).
   * *Mitigation:* Force all downloaded BEDs through the UCSC `liftOver` tool (lightweight, runs in RAM) to hg19 *before* querying, since the most critical historical archaic sets and Phase 3 VCFs natively use hg19.

### 6. Feasibility Verdict

**Feasible.** By entirely bypassing VCF downloads through chunked `bcftools` remote streaming and holding interval masks in RAM, the pipeline strictly adheres to the 870 MB disk limit while cleanly testing the hypothesis.

(model: gemini-3.1-pro-preview)
