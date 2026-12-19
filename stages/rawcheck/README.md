# Raw-genotype check of disputed windows: D&S (ArchIE) vs TRACE (16 Dec 2026, ET)
**UNTESTED HYPOTHESIS. This is a heuristic look at raw genotypes, not a formal test.** The question: at windows where D&S/ArchIE calls high-frequency archaic ancestry in Yoruba but TRACE calls ~0% ghost, do the raw 1000 Genomes genotypes show archaic-like signatures?

## Data and sources (all streamed by region; nothing stored but small per-window arrays, now deleted)
- **D&S 2020** ArchIE per-haplotype calls (hg19): Durvasula & Sankararaman, Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097 (paper CC BY-NC 4.0). Data from github.com/sriramlab/afr_archaic_maps, with no explicit data license. Carriers come from the **per-haplotype file**. The released freq map sits one 50 kb window to the right of it (see ../subtract/README.md). In the raw data, the ArchIE carriers form a clearly distinct, divergent haplotype group *in their own window*. That supports the per-haplotype coordinates, though I didn't test it formally.
- **TRACE**: Zhang et al. 2026, Science 393:eaef8874, doi:10.1126/science.aef8874. Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0). I used the hg38-lifted YRI frequency per window from ../subtract/.
- **1000 Genomes phase 3** (hg19, ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/, tabix .tbi plus HTTP range requests). 1000 Genomes Project Consortium 2015, Nature 526:68. IGSR data are freely available without restriction (IGSR data reuse policy; cite the consortium). Used: the 50 D&S YRI individuals (100 haplotypes), CEU (99) and CHB (103) as the outgroup, and the INFO **AA** ancestral allele (both upper- and lower-case calls; only biallelic SNPs where AA matches REF or ALT).
- **Altai Neanderthal**: Prüfer et al. 2014, Nature 505:43. cdna.eva.mpg.de/neandertal/altai/AltaiNeandertal/VCF/ (all-sites "hg19_1000g" VCFs). **No tabix index exists**, so I located regions by seeding from the Denisovan index and probing BGZF blocks with range requests.
- **Denisovan**: Meyer et al. 2012, Science 338:222. cdna.eva.mpg.de/denisova/VCF/hg19_1000g/ (with .tbi). Both MPI-EVA genomes are public research releases; the server states no formal license. Cite the papers. Archaic genotypes were used only where GT was called, DP ≥ 10 and MQ ≥ 30.
- **Genetic map** for control matching: Beagle plink.GRCh37.map (HapMap II, Auton), bochet.gcc.biostat.washington.edu/beagle/genetic_maps/. Public, no named license.

**Downloaded: ≈ 481 MB total.** That is 455.9 MB of range requests (1000G about 75 MB, archaic about 315 MB, plus about 66 MB of early test and debug fetches), the 23.9 MB map zip, and about 1 MB of headers and panel. The ceiling was raised to 2 GB mid-run, so all windows were completed.

## Windows (hg19, 50 kb, D&S YRI strict = P ≥ 0.9999)
- **A, disputed**: top 30 by D&S strict frequency with D&S ≥ 30% and TRACE YRI ≤ 2% (126 qualified). Median D&S frequency 0.64, TRACE 0. These are 26 distinct loci (some windows are adjacent).
- **B, agreement**: 25 windows in both methods' top 5%, ranked by the lower of the two percentiles. Median D&S 0.13, TRACE 0.11.
- **C, controls**: 110 windows with D&S = 0 at both P ≥ 0.9999 and P ≥ 0.9, mask ≥ 0.7. Each A/B window got its 2 nearest matches on log recombination rate (cM/Mb) and mask overlap.
- Archaic genomes were fetched for all A, all B, and 30 random C windows.
- Two windows were skipped because 1000G has no AA calls there: A chr2:132,960,178 and C chr8:6,811,739.

## Measures (none use ArchIE scores beyond defining carriers, and none use TRACE)
- **Carriers**: haplotypes with ArchIE P ≥ 0.9. The D&S file doesn't say which phased haplotype is which, so for individuals with one archaic copy I took the haplotype with more Yoruba-private derived alleles. The same rule was applied to controls.
- **Non-carriers**: both haplotypes of individuals with no copies.
- **Controls**: carrier copy-number vectors were borrowed from A/B windows (20 draws per window), assigned two ways: **C_rand**, to random individuals; **C_sel**, to the individuals with the most Yoruba-private derived alleles. C_sel mimics a method that hunts for unusual haplotypes.
1. Divergence: mean pairwise differences carrier×non-carrier, divided by non-carrier×non-carrier. Needs at least 4 non-carrier haplotypes.
2. Carrier-specific private variants: derived frequency ≥ 0.5 in carriers, ≤ 0.05 in non-carriers, absent from all CEU and CHB. The S*-like cluster is the largest group of such variants linked at r² ≥ 0.8.
3. Archaic sharing: the share of those variants where Altai or Denisovan carries the derived allele. It is compared with other Yoruba-private variants and with variants shared with Eurasians.
4. LD: mean r² among carrier-specific variants, and their span.
5. Carrier-free window statistics: Yoruba-private derived variants at ≥ 20% or ≥ 50% frequency, and YRI–Eurasian vs YRI–YRI divergence.

## Results (medians; Mann–Whitney two-sided; full tables in rawcheck_results.csv, rawcheck_tests.csv, rawcheck_archaic_pooled.csv)
| measure | A disputed | B agreement | C_sel | C_rand | A vs C_sel p | A vs B p |
|---|---|---|---|---|---|---|
| carrier haplotypes (of 100) | 69 | 25 | 52 | 51 | – | – |
| divergence ratio (n: A 17, B 25) | **4.30** | 1.91 | 1.31 | 1.02 | 2e-10 | 1.5e-4 |
| carrier×non-carrier differences vs control Yoruba diversity | **2.4×** | 3.0× | 1.1× | – | – | – |
| carrier-specific private variants / 50 kb | **7** | 14 | 0.5 | 0 | 0.017 | 0.58 |
| S*-like linked cluster size | **6** | 7 | 0.5 | 0 | 0.015 | 0.48 |
| mean r² of those variants | 0.77 | 0.91 | 0.93 | – | 0.002 | 0.016 |
| Yoruba-private variants at ≥20% (no carriers needed, all 29 A) | **23** | 3 | 1 | 1 | 5e-9 | 9e-5 |
| YRI–Eurasian / YRI–YRI divergence | 1.06 | 0.92 | 1.03 | 1.03 | 0.09 | 3e-5 |
| SNP density (segregating / kb) | 6.4 | 9.0 | 5.5 | 5.5 | 0.002 | 1e-5 |
Controls' 95th percentile for Yoruba-private variants at ≥20% is 10, and their 99th percentile is 16.

**Archaic allele sharing (pooled):**
| | Altai: carrier-specific | Denisovan: carrier-specific | Altai: other YRI-private | Denisovan: other YRI-private | Altai / Denisovan: variants shared with Eurasians |
|---|---|---|---|---|---|
| A | **53/235 = 22.6%** | **32/219 = 14.6%** | 2.7% | 1.4% | 26.5% / 26.4% |
| B | 95/522 = 18.2% | 49/516 = 9.5% | 2.4% | 3.2% | 32.1% / 29.1% |
| C_sel | 2.7% (few sites) | 3.7% | 0.9% | 1.2% | 22.2% / 22.3% |
Sharing is very uneven across windows. For example, chr16:70.51 Mb has 22/37 Altai and 19/32 Denisovan matches, and chr2:56.81 Mb has 9/10 for both. Many A windows have 0 matches.

## Plain reading (verdict logic as briefed)
- **A does not look like controls.** The disputed windows hold real, Yoruba-specific, highly divergent haplotype blocks with clusters of linked private variants. On divergence and private-variant clusters they look like the agreed windows (B) and sit far above both control types, including C_sel, the control built to pick unusual haplotypes. A carries far *more* high-frequency Yoruba-private variants than B. That fits A being exactly the high-frequency cases. So "ArchIE false alarms on random noise" is **not supported**. TRACE is missing (or labelling differently) real, unusual haplotype structure.
- **Whether it is archaic is not settled.** The carrier-specific variants match Neanderthal and Denisovan genomes about 8–10× more often than other Yoruba-private variants, with Altai > Denisovan. But that rate (15–23%) is about the same as for old variants shared with Eurasians (26%). That is what any *old* lineage would show. It can't by itself separate (a) ghost archaic introgression, (b) deep population structure inside Africa (Ragsdale et al. 2023), or (c) an old haplotype kept by balancing selection. A recent Neanderthal back-migration would predict much higher Altai matching. The ≈23% here is far below that, so this is not mainly Neanderthal DNA.
- Overall: **mixed, leaning toward "a real signal TRACE misses"**, with the "archaic vs deep African structure" question still open.

## Limits
- **Circularity**: ArchIE's features include divergence from a non-African reference, private-variant counts and S*-type statistics. Carriers will look divergent and private partly by construction. C_sel only partly controls for this.
- In 12 of 29 A windows, ArchIE calls 85–100% of haplotypes archaic, leaving fewer than 4 non-carriers. Carrier-based measures cover only 17 A windows, and only 11 of those have archaic data with carrier-specific variants. The carrier-free measure (high-frequency private variants) covers all 29.
- Phase ambiguity for single-copy individuals was resolved by a private-variant rule, applied the same way to controls.
- Small samples: 50 YRI individuals, 50 kb windows, 26 distinct A loci. Windows on the same chromosome aren't fully independent.
- B and A differ in frequency and SNP density. Controls are matched to recombination rate and mask, not to SNP density (A 6.4 vs C 5.5 sites/kb).
- Archaic genomes are single high-coverage individuals. AA calls include low-confidence ones.
- No ESN, GWD or MSL genotypes; no chrX.
- This is not the D&S frequency-spectrum model, and not a TRACE rerun.

## Files
select_windows.py → windows_selected.csv; fetch.py (region streaming with byte accounting); analyze.py → rawcheck_results.csv, rawcheck_tests.csv, rawcheck_archaic_pooled.csv; plots.py → rawcheck_boxplots.png, rawcheck_archaic_match.png. Scratch files (per-window arrays, map zip, logs) were deleted after the run. Total bytes were taken from the fetch log before deletion.
