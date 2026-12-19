# OSF Preprints Submission Fields (Draft for Review — Do Not Submit Yet)

## Recommended Preprint Server & Subject
- **Recommended server:** **OSF Preprints** (`https://osf.io/preprints/`) — free, open-access, mints a permanent DOI, supports independent researchers without institutional affiliation or endorsement requirements, and accepts exploratory population-genetics preprints.
  - *Alternative to consider if desired:* **EcoEvoRxiv** (for evolutionary biology) or **bioRxiv** (Evolutionary Biology / Genomics — note bioRxiv screening can be stricter for independent non-affiliated exploratory preprints).
- **Recommended Subject Categories (OSF taxonomy):**
  - `Life Sciences` → `Genetics and Genomics` → `Population Genetics`
  - `Life Sciences` → `Evolution` → `Evolutionary Biology`
  - `Life Sciences` → `Genetics and Genomics` → `Genomics`

---

## Title
Deeply Diverged African Haplotypes Challenge Models of Ancestral Structure and Ghost Admixture

## Author
R. Taylor (Independent Researcher)

## Abstract (≤250 words)
Whether deeply diverged haplotypes in African genomes reflect discrete admixture from unsampled archaic lineages ("ghost populations") or deep ancestral structure remains debated. Auditing ancestral recombination graph (TRACE) archaic calls, we isolated a 34.3-kb haplotype on chromosome 10q21.2 ("chr10 block D"; hg19 `chr10:66,424,408–66,458,668`; hg38 `chr10:64,664,651–64,698,911`) in a protein-coding gene desert. Sub-Saharan-Africa-private outside recent gene flow, block D occurs in ~13% of sub-Saharan African haplotypes (171/1,322 in 1000G AFR; 28/196 in HGDP Africa), 11/312 Middle Eastern haplotypes on African-like flanks, and 0/2,992 European, East Asian, and South Asian haplotypes (0/56 Oceania). Its closest archaic match is the Altai Denisovan (17 shared derived alleles), while all three high-coverage Neanderthals match ordinary humans (27/28).

30x read checks, 23 HPRC Release 2 / HGSVC3 long-read Block D assemblies (0 SVs/inversions), ±500 kb African-like flanks on all 11 Middle Eastern carriers, Altai Denisovan read checks (31–35×, MQ 35, homozygous D at 49/55 VCF sites with a partial edge match), primate alignments (human–chimp divergence 0.974%), and neutrality/regulatory scans (all-AFR Tajima's D = −0.92; 0/26 BetaScan top-1% hits; 1 ENCODE3 cCRE EH38E1473474, 7 in ENCODE4, no protein-coding gene) are inconsistent with technical, inversion, mutation-hotspot, or classic balancing-selection artifacts. Chimp-calibrated clock dating (conditional on the assumed mutation rate and no gene conversion) places the D-versus-ordinary split at ~4.19–4.79 Ma (uncalibrated 3.42 Ma on the catalog clock; 3.32–4.03 Ma pairwise; #2–#3 of 327 windows), with four ancient Block D carriers in East and Southern Africa back to ~7,070 BP (Kisese II, Tanzania, supported by the broader damage-proof set but with only 1 deep / 0 ordinary read at its single strict damage-safe transversion site; Ballito Bay A, Western Cape I9133 and Champagne Castle cha001 confirmed on strict transversions); Shum Laka I10872 (~7,771 BP, Cameroon) is unresolved at Block D. A strict-threshold census (~0–25 stretches) and a two-tier 22-autosome catalog (34 verified Denisovan-only, block D #4; 20 Neanderthal-only; 15 both-archaic) fall inside empirical-map neutral ILS expectations (7–57) and 8–23× below a 1% Denisovan-like pulse (258–792). However, deCODE 2010 pedigree checks do not confirm genome-wide coldspot clustering (42nd percentile overall; block D ~0 cM/Mb), the 34:20 ratio remains an open question, and 0 panmictic ILS simulations (750 Mb/case) reached block D's divergence (34.2 vs. max 29.4/10 kb). As an untested locus-specific hypothesis, block D does not fit a recent Denisovan-like pulse and sits at or beyond the extreme tail of plain panmictic ILS—best explained by deep ancestral structure (Ragsdale et al. 2023), an older non-Denisovan ghost lineage, or local mutation-rate/gene-conversion effects.

**Version v4.3 (19 December 2026, untested hypothesis):** The uploaded manuscript is draft v4.3 (19 December 2026). Versions v4.1, v4.2 and v4.3 keep the v4.0 findings and apply only wording, citation and clarity corrections from three-judge review checks; no findings changed. The v4.0 notes below describe the newest analyses.

**v4.0 update (19 December 2026, untested hypothesis):** Real flanking recombination maps around the 34 Denisovan-looking stretches plus short-patch gene conversion leave simulated 250 ka ghost stretches 1.52-1.76x the long-read median of all 34 (caller-measured 123.8 / 106.9 kb), so the length gap is not closed. The 34:20 Denisovan-to-Neanderthal split shows no callable-site imbalance, matched comparisons give 34:20, 34:19 and 33:21 (p = 0.053-0.134), and the second-stage outside-Africa cutoff does not change the counts; the first-stage window-picking filter remains untested.

**v3.6 update (19 December 2026, untested hypothesis):** Long-read lengths of the 34 Denisovan-looking stretches are essentially unchanged from short-read lengths (paired median ratio 1.00), and the 8 stretches at 10-15% African frequency are spread across all five 1000 Genomes African populations. Fixing simulated recombination at the real 0.411 cM/Mb shortens simulated stretches by only ~17-21%, leaving them ~1.7-2.0x longer than the real ~60 kb.

**v3.5 update (18 December 2026, untested hypothesis):** A stretch-length test moving the ghost pulse into Africans earlier, to 350-550 ka, shortens simulated unbroken stretches only partway (all-types medians mostly ~76-118 kb, versus 125.2-139.0 kb at 250 ka and ~60 kb in the real catalog), while ultra-deep Denisovan-looking stretches fall to 0 at 350 ka/1.5% and in every 450-550 ka run. The roughly twofold length gap remains an open challenge for single-pulse ghost models.

**v3.4 update (18 December 2026, untested hypothesis):** Follow-up checks show the 34 Denisovan-looking stretches and 134 deep stretches matching neither archaic genome share the same unbroken length (59.8 vs. 60.3 kb), length-based age (~127 vs. ~116 ka), pan-African footprint, and protein-coding gene-desert depletion; subsets of the 34 occur in ancient African genomes from ~2,000 to ~7,800 BP; no X-chromosome or sperm-gene blank spot is found. Under realistic non-crossover gene conversion, the Ragsdale 2023 and Cousins 2025 split-and-merger models lose 98–100% of ultra-deep Denisovan-looking stretches, while a tuned ~2.75 Ma ghost population (1.5% at 250 ka) gives 12.36 ± 6.91 versus the real 12, with highlighted caveats that simulated tracts are ~2.3–2.5x longer than real ones and counts rest on 1–3 simulated stretches.

## Tags
`population genetics`, `incomplete lineage sorting`, `archaic hominin`, `Denisovan`, `ghost population`, `African genomics`, `ancient DNA`, `chr10`, `open data`, `exploratory`

## License
Creative Commons Attribution 4.0 International (`CC-BY-4.0`) for preprint text and figures; companion analysis code licensed under `MIT`.

## Conflict of Interest Statement
None. This work was conducted independently using only free, publicly available genomic datasets and local open-source computing tools, with no external funding or competing financial interests.

## Data and Code Links
- **Code & results repository:** `https://github.com/FloridaHurricane/denisovan-west-african-ghost-dna`
- **Primary public data sources:** 1000 Genomes Project Phase 3 & NYGC 30x (ENA `ERP114329`), gnomAD HGDP+1KG v3.1.2, HPRC Release 2, HGSVC3 v1.0, MPI-EVA archaic genomes (`cdna.eva.mpg.de`), HapMap II GRCh37 genetic maps, Ensembl EPO primate alignments, UCSC Genome Browser REST API, ENA ancient African BAMs (`PRJEB21878`, `PRJEB22660`, `PRJEB40005`, `PRJEB49291`, `PRJEB49419`, `PRJEB59008`), TRACE dataset (Zenodo `10.5281/zenodo.19685110`).
