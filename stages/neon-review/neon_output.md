(a) CRITIQUE OF METHODS AND CONCLUSIONS

Main flaws and hidden confounds
- Ancestral-state mispolarization and gBGC: The CSFS high-frequency excess (>80% bins) is highly vulnerable to ancestral-allele (AA) errors (especially at hypermutable CpG sites) and GC-biased gene conversion (gBGC), both of which push derived alleles into the >80% tail and mimic a U-shaped CSFS. Neither CpG filtering, multi-outgroup polarization checks, nor gBGC stratification was applied.
- Background selection (BGS) and flat neutral null: Checkpoint 3 simulated constant mutation and recombination rates with no selection. BGS reduces local effective population size and distorts the SFS; omitting it inflates the apparent fit of archaic introgression.
- Circularity and ascertainment bias in D&S windows (W): Selecting windows by ArchIE archaic-segment frequency in 1000G YRI conditions directly on the same genotypes used to build the CSFS. The drop in excess in the >=20% band (0.84 vs. 1.96 in 10–20% and 2.11 in 5–10%) is a mechanical ascertainment artifact: alleles on segments at >=20% frequency fall into the 20–80% denominator rather than the >80% numerator, depressing the ratio.
- Spectrum proxy and poor bulk fit: Collapsing the CSFS to a single >80%/20–80% ratio discards linkage disequilibrium and tract-length information. Dropping the lowest 9 bins drops `p_boot` to ~0.01, indicating the msprime ghost model actually misfits the bulk of the spectrum and relies heavily on the low-frequency tail.
- TRACE recall (~50%) and GRCh38-to-hg19 liftover: Low recall contaminates the "non-shared" (R, T) sets with false-negative shared tracts, attenuating any true contrast. Lifting 1-kb bins from GRCh38 to hg19 can fragment tract boundaries and enrich for alignment/paralog artifacts.
- Narrow demographic null: Testing only a two-deme constant-migration model on top of Gravel 2011 does not rule out more realistic African demographies, weakly structured stem models (Ragsdale et al. 2023), or 80/20 merger models (Cousins et al. 2025).
- Ancient DNA power and pooling: Pooling 1000G AFR (which includes admixed ASW/ACB and East African LWK) blurs West-African-specific frequencies. Conditioning on >=5% AFR derived alleles absent outside Africa mostly captures ordinary African variation, leaving almost no power to detect a 1–5% ghost component in Ballito Bay.

Over-stated vs. under-stated conclusions
- Over-stated: Rejecting "deep structure" in Checkpoint 3 (`delta loglik -361`). Only one simplistic constant-migration model was tested without BGS, AA error, or variable $N_e$.
- Under-stated: The "shared-tract paradox" in Checkpoint 4. Shared TRACE tracts (S) have ~2x higher Vindija-shared SNP density (923 vs. 426/Mb) yet a significantly *lower* CSFS excess (1.18 vs. 1.53, p=0.003)—the exact opposite of the +0.8 to +1.8 prediction from msprime. This is the strongest empirical lead in the briefing and should be investigated directly rather than set aside as inconclusive.

---

(b) DEEPER, NOVEL, TESTABLE HYPOTHESES (WORLDWIDE SCOPE)

1. Resolving the Shared-Tract Paradox: Balancing Selection, Structural Variants, or ARG Artifacts?
- Pitch: TRACE's all-human shared tracts (S) show 2x SNP density but depressed CSFS excess because they are enriched for balancing selection, segmental duplications, or paralogous mapping artifacts rather than neutral archaic introgression.
- Why new: Prior work (D&S 2020; Zhang et al. 2026) did not cross-validate TRACE shared tracts against CSFS shape, HWE, and structural-variant/balancing-selection annotations.
- Open datasets: TRACE Zenodo (`10.5281/zenodo.19685110`, <500 MB); UCSC GRCh38 tracks (segmental duplications, MHC/HLA, mappability, ~50 MB); Murphy et al. 2022 B-map (`10.7554/eLife.76065`, <20 MB); 1000G 30x GRCh38 VCFs (Byrska-Bishop et al. 2022, `10.1016/j.cell.2022.08.004`, IGSR HTTP).
- Fits 5.3 GB?: Yes (~0.5–1.0 GB). Work natively in GRCh38 (no liftover) and tabix-stream only the 507 S segments (24.8 Mb) plus 25 Mb of matched controls.
- Expected signal: Balancing selection -> enrichment in immune/MHC loci, elevated Tajima's D, excess intermediate-frequency alleles. Mapping/SV artifact -> enrichment in segmental duplications and HWE heterozygote excess. True neutral ghost -> normal HWE, no SV enrichment, and restored positive CSFS excess once liftover is removed.
- How it could fail: If S is a mixture of true ghost tracts and balancing-selection loci, aggregate enrichment tests may be noisy.

2. Recombination-Clock Dating of Global TRACE Ghost Tracts
- Pitch: Comparing the genetic length distribution (in cM) of TRACE ghost tracts across African and non-African populations tests whether introgression was a single pre-OOA pulse or includes younger regional pulses (e.g., in West Africa).
- Why new: Zhang et al. 2026 dated coalescence (~0.83 Ma) via ARG branch lengths; recombination-clock dating of tract lengths (analogous to Moorjani et al. 2016 for Neanderthals) has not been applied comparatively across TRACE's global populations.
- Open datasets: TRACE Zenodo (`10.5281/zenodo.19685110`); public GRCh38 genetic map (HapMap/deCODE, <50 MB).
- Fits 5.3 GB?: Yes (<0.1 GB). Purely tabular coordinate analysis; zero VCF streaming.
- Expected signal: Single pre-OOA pulse -> similar exponential decay rate (in Morgans) across YRI, CEU, CHB after accounting for local recombination and OOA bottleneck drift. Younger West-African pulse -> heavier right tail (longer tracts in cM) in West Africans than non-Africans.
- How it could fail: TRACE's ~50% recall and SINGER tract-splitting/stitching biases can distort tract lengths; OOA bottlenecks can lengthen surviving non-African tracts independently of admixture time.

3. Regional vs. Pan-African Ghost Ancestry in Central African Foragers (Mbuti, Biaka) and Khoe-San
- Pitch: Testing CSFS excess and TRACE tract occupancy across Mbuti, Biaka, San, and YRI in the same genomic windows separates a pan-African ghost from West-Africa-specific or Central/Southern-specific ghost lineages (debated since Lipson et al. 2020 and Lorente-Galdos et al. 2019, `10.1186/s13059-019-1684-5`).
- Why new: D&S 2020 was restricted to 1000G West Africans; directly comparing CSFS excess and TRACE tracts across Central African foragers and Khoe-San in matched windows has not been done.
- Open datasets: HGDP WGS VCFs (Bergström et al. 2020, `10.1126/science.aay5012`, IGSR/EBI HTTP, tabix-indexed; includes Mbuti, Biaka, San, Yoruba); Vindija 33.19 VCF (MPI-EVA HTTP).
- Fits 5.3 GB?: Yes (~1.5–2.0 GB). Tabix-stream 150 random 200-kb windows (30 Mb) from HGDP and Vindija.
- Expected signal: Pan-African ghost -> uniform CSFS excess and shared TRACE tract occupancy across YRI, Mbuti, Biaka, and San. West-Africa-only ghost -> elevated excess in YRI only. Distinct Central/Southern ghost -> elevated excess in Mbuti/San in windows *not* enriched in YRI.
- How it could fail: Small HGDP sample sizes (~13 Mbuti, ~22 Biaka, ~6 San) force projection to $n=10–12$ chromosomes, reducing resolution in the >80% CSFS tail.

4. Separating Pan-Human Ghost Ancestry from Divergent Denisovan Substructure in Oceania and South Asia
- Pitch: Testing whether TRACE ghost tracts in Asians/Oceanians overlap divergent Denisovan (D1/D2) haplotypes or carry excess Denisova 3 allele sharing determines whether non-African "ghost" calls are confounded by Denisovan substructure (debated for South Asians/Andamanese).
- Why new: Browning et al. 2018 (`10.1016/j.cell.2018.02.031`) and Jacobs et al. 2019 (`10.1016/j.cell.2019.02.035`) mapped multiple Denisovan pulses, but overlap with TRACE's ~0.5–1% all-human ghost has not been audited.
- Open datasets: TRACE Zenodo (`10.5281/zenodo.19685110`); HGDP VCFs (Papuan, Bougainville, South Asian) or SGDP VCFs (Mallick et al. 2016, `10.1038/nature18964`, includes Onge/Jarawa); Altai Denisova 3 VCF (MPI-EVA HTTP).
- Fits 5.3 GB?: Yes (~1.5 GB). Stream only TRACE non-African ghost tracts (~20–30 Mb) plus matched controls in HGDP/SGDP and Denisova 3.
- Expected signal: Denisovan misclassification -> elevated Denisova 3 sharing (or deep divergence from Vindija/Denisova 3 specific to Oceanians/South Asians) and absence in Africans. True pan-human ghost -> equal divergence from Vindija and Denisova 3, shared with Africans.
- How it could fail: If TRACE's Zenodo release lacks Oceanian or Andamanese populations (uncertain without inspecting the archive), testing is restricted to EAS/SAS tracts projected onto HGDP/SGDP.

5. Ancestral-State Error and gBGC Control of the CSFS U-Shape
- Pitch: Stratifying the YRI and global CSFS by CpG status, gBGC mutation class (AT↔GC vs. gBGC-neutral AT↔TA and GC↔CG transversions), and multi-outgroup (chimp-gorilla-orangutan) concordance quantifies how much of the 1.48 excess is a polarization/gBGC artifact.
- Why new: D&S 2020 used 1000G AA without stratifying the CSFS excess by gBGC class or CpG status; this is a decisive methodological control.
- Open datasets: 1000G 30x + Vindija 33.19 over 40–50 Mb of random windows; Ensembl EPO ancestral fasta or UCSC primate alignment tracks (<100 MB for target regions).
- Fits 5.3 GB?: Yes (~0.5–0.8 GB).
- Expected signal: Artifact -> excess collapses toward ~1.0–1.1 in non-CpG, gBGC-neutral transversions. True archaic/deep structure -> excess remains ~1.4–1.5 across all mutation classes.
- How it could fail: Restricting to non-CpG transversions cuts SNP counts by ~70%, widening bootstrap confidence intervals (mitigated by using 50 Mb instead of 30 Mb).

6. Deep-Time Purifying Selection and Desert Overlap on Global Ghost Tracts
- Pitch: If TRACE ghost tracts are true ~0.83 Ma archaic introgression, they should be depleted in functionally constrained (low-B-statistic, conserved exon) regions and in known Neanderthal/Denisovan deserts worldwide.
- Why new: Purifying selection against Neanderthal/Denisovan ancestry is established (Sankararaman et al. 2016, `10.1016/j.cub.2016.03.037`), but whether TRACE's global ghost tracts show the same constraint profile and desert overlap is untested outside the TRACE preprint.
- Open datasets: TRACE Zenodo (`10.5281/zenodo.19685110`); Murphy et al. 2022 B-map (`10.7554/eLife.76065`); UCSC GRCh38 RefSeq exons and phastCons; published Neanderthal/Denisovan desert coordinates.
- Fits 5.3 GB?: Yes (<0.2 GB). Purely interval-overlap and correlation analysis.
- Expected signal: True archaic introgression -> positive correlation between ghost tract density and B-statistic, plus depletion in Neanderthal/Denisovan deserts. ARG/balancing-selection artifact -> flat or negative correlation with B-statistic.
- How it could fail: BGS reduces local $N_e$ and shortens coalescent times, which can *mechanically* reduce ARG-called ghost tracts in low-B regions even without selection against archaic alleles; requires a neutral msprime control with local $N_e$ scaled by B.

7. Joint 2D-CSFS (YRI vs. CEU/CHB) to Separate Weakly Structured Stem from Ghost Pulses
- Pitch: Extending the 1D YRI CSFS to a 2D conditional SFS (joint allele frequency in YRI and Neanderthal-masked CEU/CHB, conditioned on Vindija derived) separates a West-Africa-only ghost, an all-human pre-OOA ghost, and a Ragsdale et al. 2023 weakly structured stem.
- Why new: Checkpoint 3 showed 1D YRI CSFS cannot distinguish a 1% all-human ghost from a 1% West-Africa-only ghost; the 2D-CSFS directly uses African/non-African frequency covariance.
- Open datasets: 1000G 30x (YRI, CEU, CHB) + Vindija 33.19 over 50 Mb of random windows; published Neanderthal tract maps for CEU/CHB (e.g., Browning et al. 2018, <50 MB) to mask Neanderthal introgression.
- Fits 5.3 GB?: Yes (~1.0–1.5 GB).
- Expected signal: West-Africa-only ghost -> high-frequency YRI alleles (>80%) are depleted in CEU/CHB. All-human pre-OOA ghost -> high-frequency YRI alleles are co-enriched at high frequency in CEU/CHB. Weakly structured stem -> smooth intermediate covariance across frequency bins.
- How it could fail: Incomplete masking of Neanderthal tracts in CEU/CHB will leak Vindija-derived alleles into non-Africans and mimic an all-human ghost.

---

(c) WHAT WOULD MOST HELP AND TOP 3 RANKING

Extra information or data that would most help
1. Reading the published Zhang et al. 2026 (TRACE) Science main text and supplement—specifically their false-positive rates, BGS/balancing-selection controls, and the exact population list in the Zenodo archive.
2. Realistic msprime nulls incorporating BGS (or local $N_e$ scaling) and updated African demography (e.g., via `stdpopsim` or Ragsdale et al. 2023 parameters) instead of flat neutral Gravel 2011.
3. Indexed high-coverage ancient African VCFs/BAMs (e.g., Shum Laka if indexed, or additional Khoe-San/East African aDNA) to give the ancient-DNA test real power.

Top 3 ideas ranked by Novelty x Feasibility (within 5.3 GB / local Python)
1. Resolving the Shared-Tract Paradox (Idea 1): Directly targets your strongest, most surprising empirical result (p=0.003 opposite-sign effect), works natively in GRCh38, uses <1 GB streaming, and yields a clear biological or methodological conclusion regardless of outcome.
2. Ancestral-State Error and gBGC Control of the CSFS U-Shape (Idea 5): Low streaming cost (~0.5–0.8 GB) and an essential gatekeeper; if polarization error or gBGC drives a large share of the 1.48 excess, it fundamentally changes the interpretation of D&S 2020 and Checkpoint 3.
3. Recombination-Clock Dating + Purifying Selection on Global TRACE Tracts (Ideas 2 & 6 combined): Almost zero streaming cost (<0.3 GB, purely tabular), worldwide scope, and directly tests whether TRACE's global tracts behave like a single pre-OOA archaic pulse, regional pulses, or ARG/selection artifacts.