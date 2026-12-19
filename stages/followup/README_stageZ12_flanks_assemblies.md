# Stage Z12: Middle Eastern Flanking Haplotypes, Long-Read Complete Assemblies, and Analytical ILS Tract-Length Test on chr10 Block D

**Status:** Exploratory open-data research — **UNTESTED HYPOTHESIS** (not a proven discovery).  
**Date:** 2026-12-17  
**Target locus:** chr10 Block D — GRCh38 \`chr10:64,664,651–64,698,911\` (hg19 \`chr10:66,424,408–66,458,668\`; 34,260 bp).  
**Total data downloaded in Stage Z12:** **67.75 MB** (audited in \`stageZ12/bytes_Z12.log\`; well under the 1 GB stage cap).

---

## Summary of Findings

1. **Middle Eastern Block D carriers (±500 kb phased flanks):** **All 11 Middle Eastern Block D haplotypes sit on strongly African-like flanking haplotypes**, decisively supporting **post-Out-of-Africa gene flow from Africa into the Middle East** rather than ancient Eurasian retention.
   - Immediately outside Block D, **87.3%** (left 25 kb, L1) and **98.2%** (right 25 kb, R1) of the 10 nearest haplotypes in the combined 1000G+HGDP panel are African, compared with **13.9%** and **18.8%** in 100 random Middle Eastern non-D controls.
   - Across ±50 kb flanks, Bedouin carriers (\`HGDP00611\`, \`HGDP00638\`, \`HGDP00646\`) are **0.000 diffs/kb** (identical) to modern African D carriers (\`ASW\`/\`ESN\`/\`BantuKenya\`/\`MSL\`/\`YRI\`), and Palestinian carrier \`HGDP00731\` is **0.010 diffs/kb** from East African (\`LWK\`) D carriers with an African-like flank spanning **690 kb (0.631 cM)**.
   - The 6 Druze copies collapse into **2 identical-over-±500 kb clonal founder clusters** (\`n = 2\` and \`n = 4\`), yielding **7 distinct Middle Eastern lineages** overall.
   - Mean African-like flanking run length is **218.6 kb (0.346 cM)** across all 11 copies (**247.9 kb / 0.373 cM** collapsed to 7 lineages; strict NN10 ≥ 0.5 definition: **174.5 kb / 0.245 cM** all 11, **0.318 cM** per lineage). A rough two-sided tract-length clock ($t \approx 2 / \bar{L}_{\text{M}}$, 29 yr/gen) gives **~536–629 generations (~15.6–18.3 ka)** across the 7 lineages (~16.8–23.7 ka across all 11 copies), while the exact-match ±50 kb Bedouin/Palestinian copies point to much more recent (Holocene/historical) African gene flow alongside older Levantine–African contact; the right-flank 2.08 cM/Mb recombination hotspot rapidly truncates right flanks.
2. **Complete long-read genome assemblies (Block D ±20 kb; HPRC Release 2 v2.1 + HGSVC3 v1.0):** **Zero inversions, zero D-associated structural variants (≥50 bp), zero mobile element insertions, and zero contig breaks** across **23 unique Block D long-read assembly haplotypes**.
   - **HPRC Release 2 (Minigraph-Cactus v2.1, GRCh38; 232 samples / 464 phased haplotypes including CHM13):** **19/464 haplotypes** carry Block D (18/19 match **49/49 = 100%** of diagnostic Denisovan-shared SNPs; 1/19 \`HG01081#1\` matches 42/49 = 85.7%; 0 intermediate, 444 non-D). All 19 are African (16: GWD 6, MSL 3, LWK 2, ASW 2, YRI 1, ESN 1, ACB 1 — including **3 homozygous D individuals**: \`HG02572\`, \`HG02809\`, \`NA19443\`) or African-admixed Americas (3: PUR 2, MXL 1); **0** European, East Asian, South Asian, or CHM13.
   - **HGSVC3 (v1.0, GRCh38; 65 samples / 130 phased haplotypes):** **5/130 haplotypes** carry Block D (\`HG03520#1\`, \`NA19239#1\`, \`NA19240#1\`, \`NA19434#1\`, \`NA21487#1\`; all 49/49 = 100%), with **0 inversions** and **0/5 D carriers** on all 4 SVs in the 74.3-kb window.
   - Across both HPRC unwaved (\`vcf.gz\`, 950 records) and raw pangenome graph (\`raw.vcf.gz\`, 958 records) VCFs: **0 reverse-orientation (\`<\`) graph node traversals**, **0.00 missing bubbles per D haplotype**, exact assembled Block D length **34,244–34,251 bp** (median 34,246 bp vs GRCh38 34,261 bp; delta −17 to −10 bp), and **2,735 exact forward 31-mer matches / 0 reverse-complement matches** between \`NA19240#1\` (YRI) and GRCh38 over 74.3 kb.
3. **Analytical ILS tract-length test (Huerta-Sánchez et al. 2014) vs Stage Z11 empirical-map simulations:**
   - At the local Block D recombination rate ($r = 0.332\text{ cM/Mb}$, $L_{\text{obs}} = 34.26\text{ kb}$, 29 yr/gen), surviving intact since the **human–Denisovan split (550–765 ka)** is completely plausible: single-branch $E[L] = 11.4\text{–}15.9\text{ kb}$, $P_{\text{Gamma2}}(\ge 34.3\text{ kb}) = 0.199\text{–}0.365$ (20%–37%); two-branch $E[L] = 5.7\text{–}7.9\text{ kb}$, $P_{\text{Gamma2}} = 0.017\text{–}0.071$ (1.7%–7.1%) — orders of magnitude higher than the Tibetan *EPAS1* tract ($r \approx 2.3\text{ cM/Mb}$).
   - By contrast, keeping a single completely unbroken 34.3-kb segment across the full **4.2–4.8 Ma D-vs-ordinary coalescence time** at constant $0.332\text{ cM/Mb}$ is very rare at a single pre-specified site ($E[L] = 1.82\text{–}2.08\text{ kb}$ single-branch, $P_{\text{Gamma2}} = 1.3\times 10^{-7}\text{–}1.2\times 10^{-6}$; two-branch $P_{\text{Gamma2}} = 1.7\times 10^{-15}\text{–}1.7\times 10^{-13}$).
   - **Reconciliation with Stage Z11:** Stage Z11 full \`msprime\` coalescent simulations using the empirical HapMap recombination map produce **54.1–56.9 D-like ≥30-kb tracts per genome** under pure ILS (**7.0 ± 3.1** at $\mu = 1.5\times 10^{-8}$). There is no contradiction: (a) matching Denisovan across 34.3 kb only requires the tree to stay intact since the ~550–765 ka human–Denisovan split (where survival is 2%–37%), not 4.5 Ma; (b) genome-wide scanning over ~84,000 windows samples the extreme right tail; and (c) *PRDM9*-driven coldspots ($r < 0.1\text{ cM/Mb}$) turn over across million-year timescales. This does **not** change the paper's main conclusion: an ancient leftover (ILS) remains the favored untested hypothesis, while a ≥0.5% Denisovan-like admixture pulse (50–150 ka) remains ruled out by the genome-wide count.

---

## Part 1: Middle Eastern Carriers' Flanking Haplotypes (±500 kb)

**Data & method:** Phased biallelic SNVs (MAC ≥ 2; 25,606 SNVs across \`chr10:64,164,651–65,198,911\`) fetched by exact byte-range requests from the gnomAD HGDP+1KG v3.1.2 phased v2 BCF (GRCh38; Koenig et al. 2024; Bergström et al. 2020), paired with the HapMap II GRCh38 chr10 genetic map (Beagle). Reference panels: African (\`1KG_AFR\` + \`HGDP AFRICA\`, $n = 1,500$ haplotypes) vs non-African Eurasian (all non-AFR, non-MIDDLE_EAST haplotypes, $n = 4,942$; excluding Middle East from the reference avoids circular matching among Middle Eastern carriers). Controls: 100 random Middle Eastern non-D haplotypes and 200 African D haplotypes.

### Table 1: Per-carrier African-like flanking run lengths (25-kb sliding window, 5-kb step)

| Sample | Population | Cluster | Left flank (kb / cM) | Right flank (kb / cM) | Total flank Def A (kb / cM) | Strict Def B (cM) | Nearest AFR (±50 kb, diffs/kb) |
|---|---|---:|---:|---:|---:|---:|---|
| HGDP00611 | Bedouin | 0 | 142.5 / 0.2543 | 67.5 / 0.2042 | 210.0 / 0.4585 | 0.4585 | ASW (0.000), ESN (0.010) |
| HGDP00731 | Palestinian | 1 | 242.5 / 0.2922 | 447.5 / 0.3388 | 690.0 / 0.6310 | 0.6310 | LWK (0.010), LWK (0.010) |
| HGDP00638 | Bedouin | 2 | 102.5 / 0.1000 | 122.5 / 0.2409 | 225.0 / 0.3409 | 0.3409 | BantuKenya (0.000), MSL (0.000) |
| HGDP00685 | Palestinian | 3 | 137.5 / 0.2196 | 57.5 / 0.2030 | 195.0 / 0.4226 | 0.2777 | LWK (0.061), LWK (0.071) |
| HGDP00567 | Druze | 4 (n=2) | 22.5 / 0.0223 | 32.5 / 0.0851 | 55.0 / 0.1074 | 0.1074 | LWK (0.306), LWK (0.306) |
| HGDP00580 | Druze | 4 (n=2) | 22.5 / 0.0223 | 32.5 / 0.0851 | 55.0 / 0.1074 | 0.1074 | LWK (0.306), LWK (0.306) |
| HGDP00588 | Druze | 5 (n=4) | 172.5 / 0.2771 | 32.5 / 0.0851 | 205.0 / 0.3622 | 0.1212 | LWK (0.082), LWK (0.082) |
| HGDP00557 | Druze | 5 (n=4) | 172.5 / 0.2771 | 32.5 / 0.0851 | 205.0 / 0.3622 | 0.1212 | LWK (0.082), LWK (0.082) |
| HGDP00599 | Druze | 5 (n=4) | 172.5 / 0.2771 | 32.5 / 0.0851 | 205.0 / 0.3622 | 0.1212 | LWK (0.082), LWK (0.082) |
| HGDP00601 | Druze | 5 (n=4) | 172.5 / 0.2771 | 32.5 / 0.0851 | 205.0 / 0.3622 | 0.1212 | LWK (0.082), LWK (0.082) |
| HGDP00646 | Bedouin | 6 | 102.5 / 0.1000 | 52.5 / 0.1878 | 155.0 / 0.2878 | 0.2878 | BantuKenya (0.000), MSL (0.000) |

*Note:* All 11 carriers are heterozygous (0 homozygotes). Clusters 4 and 5 show 0 diffs/kb internal IBD across the full ±500 kb window, reflecting known Druze founder effects. All nearest African matches over ±50 kb are themselves African Block D carriers.

---

## Part 2: Complete Long-Read Assembly Check (Block D ±20 kb)

**Data & method:** Exact tabix byte-range queries over \`chr10:64,644,651–64,718,911\` (74,261 bp) in:
- **HPRC Release 2 Minigraph-Cactus v2.1 (GRCh38):** \`hprc-v2.1-mc-grch38.wave.vcf.gz\`, \`vcf.gz\`, and \`raw.vcf.gz\` (232 samples = 464 phased haplotypes, including CHM13; AWS S3 \`s3://human-pangenomics\`).
- **HGSVC3 v1.0 (GRCh38):** \`variants_GRCh38_sv_inv_sym_HGSVC2024v1.0.vcf.gz\`, \`sv_insdel_alt\`, and \`snv_snv_alt\` (65 samples = 130 phased haplotypes; IGSR/EBI FTP).
- Diagnostic Block D alleles: 49 biallelic SNPs inside Block D with African-D frequency ≥ 0.90, African non-D frequency ≤ 0.10, Altai Denisovan ≥ 1, and Vindija Neanderthal = 0 (all 49/49 matched in both HPRC v2.1 and HGSVC3).

### Table 2: Structural comparison of Block D vs non-D long-read assemblies

| Metric (chr10:64,644,651–64,718,911) | HPRC Release 2 (v2.1) | HGSVC3 (v1.0) |
|---|---|---|
| Total phased assembly haplotypes | 464 (232 samples, incl. CHM13) | 130 (65 samples) |
| Block D haplotypes identified | **19** (16 AFR, 3 AMR; 3 homozygotes) | **5** (all AFR; 4 unique vs HPRC) |
| Inversions (\`<\` graph nodes / INV calls) | **0** | **0** |
| D-specific SVs (≥50 bp) or MEIs | **0** | **0** |
| Polymorphic SVs in non-D only | 314-bp flank DEL (30%), 88-bp DEL (2%), 340-bp flank INS (0.2%) | 314-bp flank DEL (29%), 3,854-bp DEL (0.8%), 88-bp DEL (2.4%), 342-bp flank INS (0.8%) |
| Missing bubbles per D haplotype | **0.00** (max 0) | — |
| Assembled Block D length (GRCh38 = 34,261 bp) | **34,244–34,251 bp** (median 34,246 bp) | Colinear (0 D SVs) |
| 31-mer dotplot (\`NA19240#1\` YRI vs GRCh38) | **2,735** forward hits, **0** rev-comp hits | — |

*Bubble note:* Two zero-length-change bubbles (\`pos=64660372\`, 315 bp in left flank; \`pos=64682058\`, 89 bp inside Block D) appear in the unwaved VCF solely because non-D haplotypes carry polymorphic 314-bp and 88-bp deletions across those spans; inside them, D haplotypes match GRCh38 in exact length with only 1 and 3 point substitutions, respectively.

---

## Part 3: Analytical ILS Tract-Length Test (Huerta-Sánchez et al. 2014) vs Z11 Simulations

Following Huerta-Sánchez et al. (2014, *Nature* 512:194–197, doi:10.1038/nature13408), for a local recombination rate $r = 0.332\text{ cM/Mb} = 3.32\times 10^{-9}\text{ M/bp}$, tract length $L_{\text{obs}} = 34,260\text{ bp}$, and 29 years/generation, expected unbroken tract length is $E[L] = 1/(r \cdot T)$ and Gamma(2) survival probability is $P(L \ge L_{\text{obs}}) = (1 + L_{\text{obs}}/E[L])\exp(-L_{\text{obs}}/E[L])$ (Exponential tail $\exp(-L_{\text{obs}}/E[L])$ also shown).

### Table 3: Analytical ILS survival probabilities at $r = 0.332\text{ cM/Mb}$

| Divergence scenario | $t$ (gen) | $L_{\text{1b}}$ (kb) | $P_{\text{exp}}$ (1-branch) | $P_{\text{Gam2}}$ (1-branch) | $L_{\text{2b}}$ (kb) | $P_{\text{exp}}$ (2-branch) | $P_{\text{Gam2}}$ (2-branch) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Human–Denisovan (550 ka) | 18,966 | 15.88 | 1.16e-01 | **0.365** | 7.94 | 1.34e-02 | **0.071** |
| Human–Denisovan (650 ka) | 22,414 | 13.44 | 7.81e-02 | **0.277** | 6.72 | 6.10e-03 | **0.037** |
| Human–Denisovan (765 ka) | 26,379 | 11.42 | 4.98e-02 | **0.199** | 5.71 | 2.48e-03 | **0.017** |
| D vs ordinary (4.2 Ma) | 144,828 | 2.08 | 7.01e-08 | **1.23e-06** | 1.04 | 4.92e-15 | **1.67e-13** |
| D vs ordinary (4.5 Ma) | 155,172 | 1.94 | 2.16e-08 | **4.03e-07** | 0.97 | 4.67e-16 | **1.70e-14** |
| D vs ordinary (4.8 Ma) | 165,517 | 1.82 | 6.67e-09 | **1.32e-07** | 0.91 | 4.44e-17 | **1.72e-15** |
| Human–Denisovan 650 ka ($r=1.0$ cM/Mb) | 22,414 | 4.46 | 4.63e-04 | 4.01e-03 | 2.23 | 2.14e-07 | 3.50e-06 |

**Comparison with Stage Z11 empirical-map \`msprime\` simulations:** Under pure ILS on the empirical HapMap recombination map, Stage Z11 predicts **56.9 ± 6.8** (\`EMP_ILS_base\`) and **54.1 ± 6.9** (\`EMP_ILS_chr10D\`) D-like ≥30-kb tracts per genome (**7.0 ± 3.1** at $\mu = 1.5\times 10^{-8}$). The analytical single-site 4.2–4.8 Ma rate ($10^{-7}\text{–}10^{-6}$ single-branch) does not contradict Z11 because (1) matching Denisovan across 34.3 kb only requires the lineage to remain unbroken since the ~550–765 ka human–Denisovan split ($P = 2\%\text{–}37\%$), (2) scanning ~84,000 genome windows samples the extreme tail, and (3) empirical coldspots ($r < 0.1\text{ cM/Mb}$) and *PRDM9* hotspot turnover reduce historical recombination below the modern 0.332 cM/Mb average.

---

## Sources & Code

- **gnomAD HGDP+1KG v3.1.2 phased v2 BCFs (GRCh38):** Koenig et al. (2024), *Genome Research*; Bergström et al. (2020), *Science*.
- **HapMap II GRCh38 genetic map:** International HapMap Consortium (2007), Beagle PLINK format.
- **HPRC Release 2 Minigraph-Cactus v2.1 (GRCh38):** Human Pangenome Reference Consortium (AWS S3 \`s3://human-pangenomics\`).
- **HGSVC3 v1.0 (GRCh38):** Human Genome Structural Variation Consortium (IGSR/EBI FTP).
- **Analytical ILS tract-length formula:** Huerta-Sánchez et al. (2014), *Nature* 512:194–197, doi:10.1038/nature13408.
- **Code & JSON results:** \`stageZ12/part1_me_flanks.py\`, \`part2_assemblies.py\`, \`part2b_hgsvc3.py\`, \`part3_huerta_sanchez.py\`, \`plot_Z12.py\`, and \`stageZ12/results/\`.
