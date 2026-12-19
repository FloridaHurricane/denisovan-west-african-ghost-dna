### (a) Biggest Weaknesses & Overreaches in Your Conclusion

1. **Misattributing a real coalescent effect ("Branch 1") to an ARG-inference artifact.**
   Your Result 4 (Vindija-derived alleles enriched 1.1–1.3×; unfiltered gap −0.05 ns) actually reveals a *fundamental coalescent property* of any deep-TMRCA locus (>600 ka), not just an ARG quirk. In any pre-Neanderthal ghost tract (or in 2/3 of neutral deep-ILS trees), Vindija coalesces with one modern human clade before the two human clades coalesce, creating a shared internal branch ("Branch 1"). Mutations on Branch 1 are `Vindija=1` and high-frequency ($1-p$) in modern humans. Conditioning the Durvasula & Sankararaman (2020) cSFS on `Vindija=0` *mechanically deletes* these high-frequency derived alleles while keeping low-frequency ($p$) ghost-branch mutations—turning a symmetric unfiltered SFS (~0) into a negative D&S gap (−0.24). Reproducing this in `tsinfer` under no-ghost only proves that *any* deep-TMRCA ascertainment breaks the Vindija-filtered D&S test, not that `shared_all6` is an ARG artifact.

2. **Mismatch between your `tsinfer`+Vindija simulation and TRACE.**
   Including a Vindija-like genome inside `tsinfer+tsdate` couples inferred tree topologies directly to Vindija. Unless Zhang et al. (2026) inferred their ARG identically with Vindija included, your simulation may reproduce the gap via inference coupling rather than TRACE’s actual ascertainment. Likewise, Result 2’s failure to fit *any* model with a crude caller indicates your caller is not matching TRACE’s selection on deep, globally shared clades.

3. **Unexplained population heterogeneity (Mandenka ~0 vs YRI −0.24, San −0.29).**
   A purely universal ARG+filter bias should not vanish in Mandenka while hitting −0.24 in YRI. Before concluding "artifact," you must check whether Mandenka ~0 is small-sample noise (HGDP $n=22$ vs 1kG YRI $n=108$) or a real West African offset.

---

### (b) Three Candidate NEW Angles (Ranked by Discovery Potential × Feasibility)

#### 1. The Archaic-Shared Polarity ("Branch 1") & Within-Clade Diversity Test
* **Question:** Inside TRACE `shared_all6` *and* inside African-private deep-divergent tracts (West African vs San/Mbuti), is the minor haplotype systematically an **outgroup to `(Major Human + Neanderthal/Denisovan)`**, and does it show low within-clade diversity (pulse introgression) vs high diversity (stem/balancing selection)?
* **Why not published:** Standard African ghost scans—Durvasula & Sankararaman (2019 `ArchIE`, 2020), Skov et al. (2018 `hmmix`), Hammer et al. (2011), Lachance et al. (2012)—filter *out* archaic-derived alleles. Lorente-Galdos et al. (2019), Ragsdale et al. (2023), and Cousins et al. (2025 `cobraa`) infer genome-wide demography rather than tract-level `((H_maj, ND), H_min)` polarity. *(Uncertainty: Zhang et al. 2026 may have checked archaic sharing in `shared_all6`, but contrasting `shared_all6` polarity directly against West-African-private `hmmix`/divergent tracts to separate >600 ka vs <600 ka ghosts is almost certainly unpublished.)*
* **Open data & tools:** 1kG 30x phased VCFs (EBI/IGSR, streamed via `bcftools` only for target tracts), Vindija + Denisova VCFs (MPI EVA), Ensembl multi-ape ancestral allele, `hmmix` (or simple phased divergence windows), `msprime`, Python. Download: <1.5 GB.
* **1–2 day design:** Polarize non-CpG sites where Chimp=Gorilla=Orangutan=0 and **both Vindija and Denisova = 1**. Per tract, split phased African haplotypes into major ($H_{\text{maj}}$) and minor ($H_{\text{min}}$) clades and count $N_{\text{out}}$ (`H_maj=1, ND=1, H_min=0`) vs $N_{\text{in}}$ (`H_min=1, ND=1, H_maj=0`), plus minor-clade diversity $\pi_{\text{min}}/d_{XY}$. Calibrate with `msprime`.
* **Discovery vs Null:** *Discovery A:* `shared_all6` shows $N_{\text{out}} \gg N_{\text{in}}$ (confirming >600 ka super-archaic origin and yielding an ARG-free split-time ratio), while West-African-private tracts show $N_{\text{out}} \approx N_{\text{in}} \approx 0$ (proving the West African ghost is a separate, <600 ka lineage/stem). *Discovery B:* `shared_all6` shows $N_{\text{out}} \approx N_{\text{in}}$ (or $N_{\text{in}} > N_{\text{out}}$), exposing neutral ILS, balancing selection, or archaic backflow. *Null:* Weak, noisy asymmetry indistinguishable from structured-stem nulls.

#### 2. Structural-Variant, Collapsed-Paralog, and Balancing-Selection Audit of `shared_all6`
* **Question:** What fraction of TRACE `shared_all6` is driven by inversions, segmental duplications/collapsed paralogs (causing HWE heterozygote excess), or long-term balancing selection—and do the *cleaned* tracts show purifying-selection depletion (like Neanderthal deserts)?
* **Why not published:** Demographic papers (Ragsdale 2023, Cousins 2025, Durvasula 2020) control for mean B-stat/recombination, rarely decomposing tract catalogs against T2T duplications, HGSVC inversions (Porubsky et al. 2022), HWE-excess, and `BetaScan` (Siewert & Voight 2020). *(Uncertainty: Zhang et al. 2026's internal QC filters.)*
* **Open data & tools:** UCSC T2T/hg38 `genomicSuperDups`, HGSVC inversion BEDs, Bitarello et al. (2018)/`BetaScan` scores, exon/phyloP BEDs, 1kG 30x HWE tags (`bcftools +fill-tags`). Download: <500 MB.
* **1–2 day design:** Intersect the 507 tracts + matched controls with SVs, segdups, HWE-het-excess sites, and balancing-selection peaks; test functional depletion (exons, phyloP, low B-stat) on the clean subset.
* **Discovery vs Null:** *Discovery:* >25% of `shared_all6` maps to SVs/paralogs/balancing selection, or the clean subset shows strong purifying-selection depletion supporting a diverged ghost. *Null:* Clean overlap matches controls.

#### 3. Ancient African DNA (AADR 1240K) Projection & the Mandenka–YRI Cline
* **Question:** Are `shared_all6` minor alleles equally frequent in un-admixed ancient African foragers (Ballito Bay 2 ka, Shum Laka 8 ka, Mota 4.5 ka) vs modern Eurasian-admixed Africans, and is Mandenka ~0 a real West African cline?
* **Why not published:** Projecting 2026 TRACE tracts onto ancient African foragers (Lipson et al. 2020) is new. *(Uncertainty: Zhang et al. 2026 may have checked ancient Africans.)*
* **Open data & tools:** Your AADR 1240K dataset, HGDP+1kG allele frequencies, Python. Download: <500 MB.
* **1–2 day design:** Extract ~10k 1240K SNPs tagging `shared_all6` minor haplotypes; compare frequencies across ancient African foragers, modern Africans, and Eurasians; bootstrap HGDP Mandenka CIs.
* **Discovery vs Null:** *Discovery:* Significant depletion in ancient southern/central African foragers (exposing Eurasian-backflow contamination in TRACE) or sharp geographic localization. *Null:* Uniform frequencies and wide Mandenka CIs.

---

### (c) Best Choice & Step-by-Step Plan: Angle 1 (Branch-1 Polarity & Within-Clade Diversity)

Angle 1 directly resolves your original question (one vs two ghosts) *without* relying on ARG branch times or Vindija-filtered cSFS, turning tonight’s Vindija-enrichment puzzle into a decisive topological test.

1. **Build the two tract sets (3 hrs):** Keep TRACE `shared_all6` (507 segments). Generate a matched African-private set by running `hmmix` (or a simple 50 kb phased-haplotype divergence scan excluding `shared_all6`) on 1kG YRI+MSL (masking Neanderthal/Denisovan-derived sites) and separately on HGDP San+Mbuti, taking the top ~500 African-private deep tracts.
2. **Stream genotypes & polarize (4 hrs):** Using `bcftools view -R` over HTTPS/FTP, extract only those ~1,000 tract coordinates from 1kG 30x phased VCFs, Vindija, and Denisova (<1.5 GB total). Restrict to biallelic, non-CpG SNPs with high-confidence multi-ape ancestral alleles (Ensembl uppercase; Chimp=Gorilla=Orangutan) to eliminate ancestral misidentification.
3. **Call clades & compute polarity + $\pi_{\text{min}}/d_{XY}$ (3 hrs):** Per tract, cluster phased African haplotypes into 2 clades ($k$-means/hierarchical on Hamming distance; keep tracts with clear bimodal split). Label the smaller clade $H_{\text{min}}$. Count $N_{\text{out}}$ (`H_maj=1, V=1, D=1, H_min=0`), $N_{\text{in}}$ (`H_min=1, V=1, D=1, H_maj=0`), and $N_{\text{H}}$ (`H_maj=1, V=0, D=0, H_min=0`). Compute tract asymmetry $A = (N_{\text{out}} - N_{\text{in}})/(N_{\text{out}} + N_{\text{in}})$, LD consistency of Branch-1 sites on $H_{\text{min}}$, and $\pi_{\text{min}}/d_{XY}$.
4. **Calibrate with `msprime` (4 hrs):** Simulate four ground-truth scenarios (no-ghost neutral deep tail, Ragsdale 2023 structured stem, 1.5 Ma Cousins-like super-archaic ghost, and 450 ka post-Neanderthal ghost), apply the *exact same* clade-clustering and polarity script, and compare empirical $(A, \pi_{\text{min}}/d_{XY}, N_{\text{out}}/N_{\text{H}})$ distributions of `shared_all6` vs West-African-private tracts.
5. **Quick artifact filter (1 hr):** Flag tracts overlapping UCSC `genomicSuperDups`, HGSVC inversions, or HWE heterozygote excess ($p < 10^{-4}$) to verify that any asymmetry survives clean-genome filtering.