This is a well-posed empirical puzzle. Before invoking complex demographic mixtures, treat a negative conditional SFS (CSFS) gap inside ARG-called tracts as a likely **ascertainment or covariate artifact** until proven otherwise.

---

### Feasible Fixes for Gaps 1–7

1. **Gap 1 (Zenodo 403 on 1.76 GB tarball):** Do not circumvent the block. First check *Science* supplementary data tables and the TRACE GitHub repository (*unsure of exact URL*) for lightweight per-segment summary TSVs. If needed, try a legitimate free Zenodo API personal access token from a standard client; otherwise skip the tarball for now and, only after core diagnostics survive, ask the authors for a <1 MB table of `(chr, start, end, t1, t2, posterior)`.
2. **Gap 2 (Crude simulated caller):** Run an actual open ARG pipeline—**`tsinfer` + `tsdate`** (`tskit-dev`, fast) or **`Relate`** (`myersgroup.github.io/relate`)—on small `msprime` simulations (e.g., 10 replicates × 30 Mb, 30 diploids each in YRI/CEU/CHB; fits easily in 8 cores / 15 GB RAM / <1 GB disk). Apply your branch-depth threshold to the *inferred* ARGs to isolate reconstruction bias. *(Unsure which ARG engine TRACE uses internally; `tsinfer`/`Relate` still tests generic ARG-inference distortion.)*
3. **Gap 3 (Weak GEVA age proxy):** Compute tract-level genealogical depth directly from existing 1kG VCFs (using existing `AA` ancestral tags; 0 MB download): mean pairwise diversity ($\pi$) and max haplotype divergence ($d_{\max}$) normalized by local human–chimp divergence. For a direct TMRCA estimate, run `tsinfer`+`tsdate` locally on just the 507 tracts + 200 kb flanks (~250 Mb total).
4. **Gap 4 (Unmatched covariates):** Download <150 MB of open tracks matching your genome build:
   - *Recombination:* 1000G OMNI / Beagle genetic maps (`bochet.gcc.biostat.washington.edu/beagle/genetic_maps/`, ~15 MB).
   - *Background selection:* Murphy et al. CADD-based $B$-maps (`github.com/sellalab/HumanLinkedSelectionMaps`, ~30 MB).
   - *Accessibility/GC/repeats:* 1000G strict accessibility mask (`ftp.1000genomes.ebi.ac.uk`, ~15 MB) + UCSC `gc5Base` and RepeatMasker (`hgdownload.soe.ucsc.edu`, ~50 MB).
   - *Mutation rate proxy:* local CpG density + UCSC human–chimp divergence (`phyloP`/net alignment, *unsure of smallest exact file*, ~50 MB).
   - *Design:* Rematch controls via Mahalanobis or propensity-score nearest-neighbor matching (`scikit-learn`/`scipy`) on length, recombination rate ($r$), $B$, GC, accessibility, and Vindija coverage; also run a tract-level multiple regression of the CSFS gap on all covariates with block-bootstrap CIs.
5. **Gap 5 (No D&S calls):** Check `github.com/sriramlab/ArchIE` (*unsure if precomputed YRI calls are hosted there or in Sci Adv Data S1*). If absent, run **Sprime** (`github.com/browning-lab/sprime`, lightweight Java) or train ArchIE locally on 1kG YRI to test tract-level overlap with `shared_all6`.
6. **Gap 6 (YRI specificity):** Use **`bcftools view -R regions.bed`** remote tabix streaming on harmonized HGDP+1kG VCFs (gnomAD v3.1.2 public bucket or Bergström et al. 2020 HGDP EBI/Sanger FTP; *unsure of exact active mirror URL*) restricted *only* to the 507 tracts + matched controls (~50–150 MB downloaded). Recompute the exact CSFS gap in San, Mbuti, Biaka, LWK, MSL, CEU, and CHB.
7. **Gap 7 (Reproducibility):** Wrap the pipeline in **Snakemake** (or `Makefile`) with a pinned `environment.yml`, fixed seeds, a single config YAML, and a 1 Mb synthetic smoke test in a public GitHub repo.

---

### (a) Three Most Likely Mundane Explanations & Existing-Data Diagnostics

1. **Ascertainment on `shared_all6` shifts archaic haplotype frequency upward (or enriches for balancing selection), depleting the high-frequency tail.**
   - *Mechanism:* D&S's high-frequency derived excess arises when a *low-frequency* archaic haplotype ($f_{\text{arch}}$) brings in ancestral alleles, knocking fixed modern-human derived alleles down to $1 - f_{\text{arch}}$ (e.g., 0.85–0.99). Conditioning on presence across all six populations (surviving the Out-of-Africa bottleneck) enriches for higher $f_{\text{arch}}$ (or balanced loci), pushing modern derived alleles down into *intermediate* frequencies (0.3–0.7) and depleting the high-frequency bin.
   - *Diagnostic (existing data):* Plot the **full** conditional SFS across all frequency bins (0 to 1), plus Tajima's $D$, in `shared_all6` vs controls. If true, high-frequency depletion will be paired with an intermediate-frequency excess.
2. **Unmatched low-recombination / strong-BGS / low-mappability enrichment.**
   - *Mechanism:* ARG callers retain longer, deeper tracts in low-$r$ regions (stronger background selection, lower $B$) and can infer spuriously deep branches in paralogous/low-mappability regions, both of which distort the SFS away from high-frequency derived alleles.
   - *Diagnostic (existing data):* Stratify the CSFS gap by tract SNP density, heterozygosity, singleton fraction, and proximity to centromeres/telomeres (all computable from current VCFs). Check whether outlier high-het or low-SNP-density tracts drive the gap.
3. **Archaic-conditioning (Vindija/Denisovan = 0) and deep-ILS / reference bias.**
   - *Mechanism:* If many `shared_all6` tracts represent deep human–Neanderthal ILS (or Eurasian-to-African backflow) rather than a pre-Neanderthal ghost, derived alleles shared with Vindija/Denisovan are *stripped out* by the D&S filter (`archaic == 0`), artificially depressing the CSFS. GRCh37/38 reference bias toward the shared Eurasian haplotype compounds this.
   - *Diagnostic (existing data):* Compare the **unconditional** YRI SFS (no Vindija/Denisovan filter) and the **Vindija/Denisovan derived-allele sharing rate** inside `shared_all6` vs controls. If conditioning drives the gap, the depletion will shrink or reverse unconditionally, and Vindija-derived sharing will be elevated in `shared_all6`.

---

### (b) Ranking by Information Gained per Hour

1. **Three existing-data diagnostics** (full CSFS, unconditional SFS/Vindija sharing, het/SNP-density stratification) — *2–4 hrs; could solve the puzzle immediately.*
2. **Gap 4 (Covariate matching: $r$, $B$, GC, accessibility)** — *4–6 hrs; removes the biggest confounders.*
3. **Gap 6 (Remote-tabix San/Mbuti/LWK/MSL test)** — *3–5 hrs; separates West-African from pan-human effects.*
4. **Gap 3 (Tract-level $\pi / d_{\max}$ + local `tsinfer`/`tsdate`)** — *4–6 hrs; replaces weak age proxy.*
5. **Gap 2 (Inferred-ARG simulations via `tsinfer`/`Relate`)** — *8–12 hrs; tests ARG-reconstruction bias directly.*
6. **Gap 5 (Sprime/ArchIE overlap)** — *6–10 hrs; useful corroboration, secondary to CSFS mechanics.*
7. **Gap 7 (Snakemake + pinned env)** — *4–6 hrs; required before outreach, low new biological info.*
8. **Gap 1 (Zenodo tarball)** — *Lowest ROI; request a tiny summary TSV from authors only after #1–4 hold.*

---

### (c) Minimum Bar for Sending a "Puzzle" Note to the TRACE Authors

Send a concise, neutral 1-page note + reproducible GitHub repo only if **all five** hold:
1. The negative CSFS gap persists after matching on $r$, $B$-statistic, accessibility, GC/CpG, and Vindija coverage (with block-bootstrap CIs).
2. You report the **full CSFS**, **unconditional SFS**, and **Vindija/Denisovan sharing rate**, ruling out trivial Vindija-filtering artifacts and clarifying whether intermediate frequencies are elevated.
3. You show the **cross-population pattern** (YRI/MSL/LWK vs San/Mbuti).
4. At least one **inferred-ARG simulation** (`tsinfer`+`tsdate` or `Relate`) under an all-human ghost model fails to reproduce a negative gap.
5. You frame it strictly as an empirical discrepancy between `shared_all6` and D&S's CSFS statistic, asking whether per-segment `t1`/`t2` or allele-frequency ascertainment explains it.