# Zenodo Upload Metadata (Draft for Review — Do Not Submit Yet)

## Recommended Upload Type
- **Primary upload (for the manuscript):** `Publication` → `Preprint` (upload `paper.pdf` and optionally `paper.md` + `figures/`).
- **Companion upload (recommended upon making the repository public):** Enable Zenodo–GitHub integration on `https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna` to mint a separate `Software` (or `Software` + `Dataset`) DOI automatically on GitHub release, then link the two Zenodo records via `isSupplementedBy` / `isSupplementTo`.

---

## Title
Deeply Diverged African Haplotypes Challenge Models of Ancestral Structure and Ghost Admixture

## Authors
- **Taylor, R.** (Independent Researcher)

## Description (~250 words)
This exploratory, non-peer-reviewed preprint investigates a sharply bounded 34.3-kb haplotype on chromosome 10q21.2 ("chr10 block D"; hg19 `chr10:66,424,408–66,458,668`; hg38 `chr10:64,664,651–64,698,911`), identified while auditing ancestral recombination graph (TRACE) archaic calls in African genomes. Sub-Saharan-Africa-private outside recent African gene flow, block D occurs at ~13% frequency across sub-Saharan African haplotypes (171/1,322 in 1000 Genomes AFR; 28/196 in HGDP Africa), in 11/312 HGDP Middle Eastern haplotypes on African-like flanks, and in 0/2,992 European, East Asian, and South Asian haplotypes (0/56 Oceania). Its closest archaic match is the Siberian Altai Denisovan (17 shared derived alleles), whereas all three high-coverage Neanderthals (Vindija 33.19, Altai, Chagyrskaya 8) cluster with ordinary modern humans (27/28 shared derived alleles).

Using open public data—including 23 colinear HPRC Release 2 and HGSVC3 long-read Block D assemblies (0 SVs/inversions), ±500 kb flanks confirming all 11 Middle Eastern carriers sit on African-like flanks, Altai Denisovan read checks (31–35×, MQ 35, homozygous D at 49/55 VCF sites with a partial edge match: 73 D-only, 7 mixed, 15 ordinary-only read sites), primate alignments (human–chimp divergence 0.974%), and neutrality/regulatory scans (all-AFR Tajima's D = −0.92; 0/26 BetaScan top-1% hits; 1 ENCODE3 cCRE EH38E1473474, 7 in ENCODE4, no protein-coding gene)—the signal is inconsistent with technical, structural-variant, inversion, mutation-hotspot, or classic balancing-selection artifacts. Chimp-calibrated clock dating (conditional on the assumed mutation rate and no gene conversion) places the D-versus-ordinary split at ~4.19–4.79 Ma (uncalibrated 3.42 Ma on the catalog clock; 3.32–4.03 Ma pairwise; #2–#3 of 327 windows), with four ancient Block D carriers in East and Southern Africa back to ~7,070 BP (Kisese II, Tanzania, supported by the broader damage-proof set but with only 1 deep / 0 ordinary read at its single strict damage-safe transversion site; Ballito Bay A, Western Cape I9133 and Champagne Castle cha001 confirmed on strict transversions); Shum Laka I10872 (~7,771 BP, Cameroon) is unresolved at Block D. A strict-threshold census (~0–25 stretches) and a two-tier 22-autosome catalog (34 verified Denisovan-only stretches, block D #4 at 4.52 Ma; 20 Neanderthal-only; 15 both-archaic; 134 verified pan-African "neither" stretches) fall inside empirical-map neutral ILS expectations (7–57) and 8–23× below a 1% Denisovan-like pulse (258–792). However, follow-up checks on the deCODE 2010 pedigree map do not confirm genome-wide coldspot clustering (42nd percentile overall; block D ~0 cM/Mb), the 34:20 ratio remains an open question, and 0 panmictic ILS simulations (750 Mb/case) reached block D's divergence (34.2 vs. max 29.4/10 kb). As an untested locus-specific hypothesis, block D does not fit a recent Denisovan-like pulse and sits at or beyond the extreme tail of plain panmictic ILS—best explained by deep ancestral population structure (Ragsdale et al. 2023), an older non-Denisovan ghost lineage, or local mutation-rate/gene-conversion effects.

## Version v4.3 (19 December 2026) — untested hypothesis

The uploaded manuscript is draft v4.3 (19 December 2026). Versions v4.1, v4.2 and v4.3 keep the v4.0 findings and apply only wording, citation and clarity corrections from three-judge review checks; no findings changed. The v4.0 notes below describe the newest analyses.

## v4.0 update (19 December 2026) — untested hypothesis

Draft v4.0 adds two follow-up checks (Methods 2.9, Sections 3.18-3.19, Figures 20-21). Using the real recombination maps around the 34 Denisovan-looking stretches, whose +/-200 kb flanks recombine about 1.7x faster than their cores, together with short-patch gene conversion, simulated 250 ka ghost stretches measured by the caller stay 123.8 kb (1.5%) and 106.9 kb (3.0%), 1.76x / 1.52x the long-read median of all 34 (70.3 kb); true underlying ghost spans are shorter than caller-measured spans but remain 101.6 / 90.5 kb on those maps, so the length gap is not closed. Controls on the 34:20 Denisovan-to-Neanderthal split find no callable-site imbalance (931 of 1,469 sites for Altai Denisovan, Vindija and Altai Neanderthal); matched comparisons give 34:20, 34:19 and 33:21 (two-sided exact binomial p = 0.053-0.134), and relaxing the second-stage outside-Africa cutoff leaves the counts unchanged. Relaxing the first-stage window-picking filter remains untested.

## v3.6 update (19 December 2026) — untested hypothesis

Draft v3.6 adds three follow-up checks (Section 3.17, Table 5, Figures 18-19). Long-read (HPRC Release 2) unbroken lengths of the 34 Denisovan-looking stretches, paired in the same 222 people, are essentially unchanged from short-read lengths (64.6 vs 70.3 kb; median ratio 1.00; 18/34 identical, none shorter), so short-read phasing or stitching errors do not explain the length gap. The 8 real stretches at 10-15% African frequency are present at >= 5% in all five 1000 Genomes African populations and in at least one African hunter-gatherer group. With simulated recombination fixed at the real catalog median of 0.411 cM/Mb (250 ka, full gene conversion, 120 replicates each), a 1.5% pulse gives 13.20 +/- 7.58 ultra-deep Denisovan-looking stretches (real 12) and 4.12 +/- 4.12 in the 10-15% band, with median unbroken lengths of 120.7 kb (Denisovan-looking) and 114.8 kb (all types), ~17-21% shorter than the variable-map baseline; a 3% pulse gives 9.26 +/- 6.59 in the 10-15% band but 32.57 +/- 12.11 Denisovan-looking stretches. Simulated stretches remain ~1.7-2.0x longer than the real ~60 kb.

## v3.5 update (18 December 2026) — untested hypothesis

Draft v3.5 adds a stretch-length test of the tuned ~2.75 Ma ghost-population model (Section 3.16, Figure 17). Moving the ghost pulse into Africans earlier, to 350-550 ka (36 paired 5-Mb segments per condition, full gene conversion), shortens the simulated unbroken stretches only partway: all-types median lengths are 76.4-177.2 kb (mostly ~76-118 kb), versus 125.2-139.0 kb at 250 ka and about 60 kb in the real catalog. Ultra-deep Denisovan-looking stretches fall to 0 at 350 ka/1.5% and in every 450-550 ka run; only 350 ka/3% gives any (13.56 ± 13.56, from one simulated tract). Simulated 250 ka tracts sit in slower-recombining intervals (median 0.19 cM/Mb Denisovan-looking, 0.27 cM/Mb all types) than real catalog stretches (0.407 and 0.411 cM/Mb), which explains part but not all of the gap. The roughly twofold length gap remains an open challenge for single-pulse ghost models and a target for independent follow-up testing.

## v3.4 update (18 December 2026) — untested hypothesis

Draft v3.4 adds: body-trait annotation of the 34 Denisovan-looking stretches (spread across 16 autosomes; one benign canonical missense shared with the Altai Denisovan, `MS4A8` Val95Leu) and their unbroken lengths (median 59.8 kb; median pyrho YRI length-based age ~127 ka; one peak preferred over two); ancient African skeleton scoring (Ballito Bay A ~2,000 BP: 2 two-copy + 5 partial; Mota ~4,500 BP: 3 partial; Shum Laka I10872 ~7,800 BP: 2 two-copy + 5 partial; `chr3:143.41 Mb` `SLC9A9` and `chr8:13.68 Mb` in all three); X-chromosome and sperm/testis-gene tests (no blank spot) and protein-coding gene-desert depletion in the 34 (0.62x, p = 0.015) and the 134 mystery stretches (0.73x, p = 0.002); the 134 mystery stretches matching the 34 in length (60.3 vs 59.8 kb), length-based age (~116 vs ~127 ka) and pan-African footprint, with an ape check of the 7 deepest (0/6 checkable ape leftovers); and gene-conversion simulations (initiation rate 5.9e-8/bp/generation with 100 bp tracts, ~5.9e-6/bp/generation per-site involvement) in which the Ragsdale 2023 and Cousins 2025 split-and-merger models lose 98–100% of ultra-deep Denisovan-looking stretches while a tuned ~2.75 Ma ghost population (1.5% into Africans at 250 ka) gives 12.36 ± 6.91 versus the real 12. Highlighted caveats: simulated unbroken tracts (~136–153 kb) are ~2.3–2.5x longer than the real 59.8 kb, and the simulated Denisovan-looking counts rest on only 1–3 stretches. Several catalog stretches overlap segments already labelled archaic/ghost by TRACE (Zhang et al. 2026); the contribution is their characterization, not first observation.

## Keywords
- population genetics
- incomplete lineage sorting
- archaic hominin
- Denisovan
- ghost population
- chromosome 10
- African genomics
- ancient DNA
- open data
- coalescent simulation

## License
- **Preprint text and figures:** Creative Commons Attribution 4.0 International (`CC-BY-4.0`)
- **Analysis code (companion GitHub repository):** MIT License (`MIT`)

## Related Identifiers
- `isSupplementedBy` / `isDerivedFrom`: `https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna`
- `references`: `10.1126/science.aef8874` (Zhang et al. 2026, TRACE, *Science* 393, corrected 11 Sep 2026)
- `references`: `10.5281/zenodo.19685110` (TRACE public segment dataset, CC-BY-4.0)
- `references`: `10.1126/sciadv.aax5097` (Durvasula & Sankararaman 2020, *Science Advances*)
- `references`: `10.1038/s41586-023-06055-y` (Ragsdale et al. 2023, *Nature*)
- `references`: `10.1038/s41588-025-02117-1` (Cousins, Scally & Durbin 2025, *Nature Genetics*)
- `references`: `10.1038/nature06258` (International HapMap Consortium 2007, *Nature*)
- `references`: `10.1093/genetics/iyab229` (Baumdicker et al. 2022, `msprime`, *Genetics*)
- `references`: `10.1038/s41586-023-05896-x` (Liao et al. 2023, HPRC, *Nature*)
- `references`: `10.1038/s41586-025-09140-6` (Logsdon et al. 2025, HGSVC3, *Nature*)
- `references`: `10.1038/nature13408` (Huerta-Sánchez et al. 2014, *Nature*)
