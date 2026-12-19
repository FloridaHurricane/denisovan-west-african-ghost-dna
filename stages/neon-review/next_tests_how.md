Here is a feasible, laptop-scale plan under your 8 GB download / 5 GB disk / 8 GB RAM constraints.

---

### 1) YRI vs. San and Mbuti
*   **Dataset:** HGDP + 1000 Genomes phased WGS VCFs (Bergström et al. 2020, Sanger FTP: `ftp.sanger.ac.uk/pub/project/hgdp/` or EBI 1kG FTP). Contains ~108 YRI, 13 Mbuti, and 6 San.
*   **Method & Software:** `bcftools` (streaming via HTTP/FTP) + Python (`cyvcf2`).
*   **Design:** Do **not** download full VCFs. Stream only your TRACE + matched-control BED intervals and ~40 samples (`bcftools view -R regions.bed -s samples.txt <remote_vcf>`). Total streamed data: **~200–400 MB**. Recompute your exact West African ghost statistic in YRI, San, and Mbuti. If the −0.24 depletion is YRI-specific (absent in San/Mbuti), that favors a West-African-specific ghost; if shared, it points to deep structure.
*   **Feasibility:** **High.**

---

### 2) Ancient African Genomes
*   **Dataset:** Allen Ancient DNA Resource (AADR v54.1/v62.0, Harvard Dataverse `doi:10.7910/DVN/FFIDCW`), which includes Shum Laka, Mota, Ballito Bay, and Iron Age Africans in EIGENSTRAT format (`.geno`/`.snp`/`.ind`, **~3 GB**).
*   **Method & Software:** Custom Python script (or `admixtools` R package / `pyadmixtools`) to parse EIGENSTRAT and compute $f_4$ / $D$-statistics.
*   **Design:** You cannot stream-subset EIGENSTRAT remotely. Download the archive, immediately extract only ~30 ancient Africans + YRI/San/Mbuti/Chimp into a tiny subset (<50 MB), and delete the full `.geno` file to stay under your 5 GB disk cap. Test $f_4(\text{Chimp}, \text{Ancient}; \text{YRI}_{\text{in-TRACE}}, \text{YRI}_{\text{out-TRACE}})$ to see if ancient West/Central Africans (e.g., Shum Laka) mirror the depletion.
*   **Feasibility:** **Partially feasible (tight on disk, scientifically limited).** AADR is a 1240K ascertained SNP array, not WGS—you can run allele-sharing ($f_4$) tests, but **not** rare-variant or SFS-based ghost statistics.

---

### 3) Head-to-Head Model Fit (Ragsdale 2023 vs. Ghost Admixture)
*   **Dataset:** None (pure simulation). Download Ragsdale et al. 2023’s published `demes` YAML files from their GitHub/Zenodo repository (**<1 MB**) and parameterize Durvasula & Sankararaman (2020)’s ghost-pulse model.
*   **Method & Software:** Python (`msprime`, `tskit`, `demes`).
*   **Design:** Simulate 50 Mb of neutral chromosomes for YRI, San, Mbuti, and CEU under both models (~10–20 minutes, <2 GB RAM). Define a TRACE proxy directly from the simulated tree sequences (segments where all humans share a deep TMRCA) and compute your exact ghost statistic inside vs. outside those segments.
*   **Feasibility:** **High—this is your strongest test.** It directly tests whether a structured stem *mechanically* produces a −0.24 depletion without any West African ghost.

---

### 4) Tract-Length & Haplotype-Divergence Shape Test
*   **Dataset:** Same streamed, phased HGDP+1kG VCFs from Test 1, restricted to 2–3 chromosomes (e.g., chr18–22, ~150 Mb; **~400 MB** streamed).
*   **Method & Software:** Python (`cyvcf2`, `numpy`, `scipy`).
*   **Design:** In 50 kb windows, identify YRI haplotypes with extreme pairwise divergence ($d_{XY}$) to CEU/San inside vs. outside TRACE regions. Compare the tract-length decay and divergence distribution against your `msprime` expectations from Test 3. A recent ghost pulse yields longer, exponentially distributed tracts with a sharp divergence peak; deep structure yields shorter, more eroded tracts.
*   **Feasibility:** **Feasible** if limited to ~100–150 Mb to stay under 8 GB RAM.

---

### 5) Independent Archaic-Segment Caller
*   **Feasibility of published calls:**
    *   **IBDmix:** **Not feasible** (requires a sequenced archaic reference genome; cannot detect an unsequenced ghost).
    *   **SPrime** (Mendeley `doi:10.17632/y7hyt83vxr.1`, <100 MB): **Not feasible** for YRI (published 1kG calls used YRI as the outgroup).
*   **Feasible alternative:** **`hmmix`** (Skov et al. 2018, `pip install hmmix`)—a lightweight, archaic-free HMM.
*   **Dataset & Design:** Stream 2–3 chromosomes of HGDP+1kG YRI (~300 MB). Use San + Mbuti as the outgroup (which masks shared stem variants and isolates West-African-specific deep tracts). `hmmix` runs in ~15 minutes/chromosome under 2 GB RAM. Test whether `hmmix`-called YRI tracts are depleted in TRACE regions. (Alternatively, run **ArchIE**, `github.com/sriramlab/ArchIE`, trained on your Test 3 simulations.)

---

### Suggested Priority
Run **Test 3** first (zero download, directly distinguishes the models), then **Test 1** and **Test 5 (`hmmix`)** on the same streamed HGDP+1kG subset (~600 MB total).