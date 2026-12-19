# Stage Z10: Closing Checks on Chr10 Block D (Flipped/Copied DNA, Local Mutation Speed, and Shuffling Rate)

**Status:** DONE (17 Dec 2026, ET). **Everything here is an untested hypothesis.** Open/public data only, free local Python (<=2 threads), mainstream scientific framing ("ghost group" or "ancient human cousin group", never "species"; no probability or excitement scores).

- **Target region:** chr10 block D, hg19 `chr10:66,424,408–66,458,668` = hg38 `chr10:64,664,651–64,698,911` (34.3 kb, band 10q21.2, gene desert). Carried by ~13% of African DNA copies and 0% of non-African copies in 1000 Genomes; closest match is the Altai Denisovan, whereas Neanderthals carry the ordinary human version.
- **Code & results:** `/workspace/ghost-dna/stageZ10/` (`check1_sv_inv.py`, `check2_divergence_clock.py`, `check3_recomb_selection.py`, `plot_Z10.py`, `results/*.json`)
- **Chart:** `followup/plots/stageZ10_closing_checks.png`
- **Total data streamed:** 89.37 MB (10.53 MB Check 1 + 54.74 MB Check 2 + 24.10 MB Check 3). All temporary scratch files deleted.

---

## Plain-English Bottom Line

All three closing checks were run to see if an ordinary technical glitch, a fast-changing spot of DNA, or a local quirk could explain away the chr10 block D finding:

1. **Flipped or copied DNA? Ruled out.** There are **zero** known DNA inversions overlapping or within 100 kb of block D across five major public catalogs (1000 Genomes Phase 3, 1000 Genomes 30x, gnomAD-SV, dbVar, and DGV), **zero** large duplicated segments inside block D (the nearest is 126.6 kb away), and **zero** inversion-style read-pair or split-read signatures at the left or right edges of block D in high-coverage 30x reads from homozygous D carriers. Combined with Stage X's even 1.0x read depth (0.996 vs 1.000, $p = 0.48$) and 99.99% D-letter purity, block D is a clean, normal, unflipped stretch of DNA.
2. **Fast-changing DNA? Ruled out.** Comparing human DNA to chimpanzee DNA in block D gives **0.974% difference** — **21% slower** than the 1.23% genome-wide average, slower than all 20 neighboring flanking windows (mean 1.266%), and at the **10th percentile** of 30 random windows on chromosome 10. Human–gorilla difference (1.684%) is right on the chromosome 10 average (1.685%). Adjusting the molecular clock for this slower local speed keeps the D-versus-ordinary split **older, not younger** (~4.19 Ma on the local-speed pedigree clock; ~3.41 Ma on a 10 Ma human–chimp coalescence ratio; and still >=2.04–2.21 Ma even under the strictest 6.0–6.5 Ma lower bound). Moreover, at all 83 D-tagging marker sites, chimpanzee and gorilla agree on 80 sites and split almost **50/50** (**42** where D has the older ape letter, **38** where ordinary has the older ape letter) — confirming two genuinely ancient sister branches of DNA.
3. **Rarely-shuffled spot? Mildly low shuffling, bounded by a hotspot on the right.** On the HapMap II GRCh37 genetic map, block D shuffles at **0.332 cM/Mb** (0.0114 cM across 34.3 kb) — about a quarter of the genome-wide mean (1.32 cM/Mb), sitting at the **35.7th percentile on chr10** and **39.6th percentile genome-wide** (below average, though not an extreme bottom-5% desert; UCSC deCODE 1-Mb average is 0.516 cM/Mb). Shuffling jumps sharply right outside block D (**2.08 cM/Mb** in the right 100 kb flank), which helps explain why the 34.3-kb stretch has such crisp edges. Tajima's D is negative in both Yoruba (**-0.44**, 73rd percentile on chr10) and all Africans (**-0.92**, 87th percentile), matching Stage W's **0 / 26** top-1% BetaScan hits — so there is no clear balancing-selection signal.

**Does the "ancient leftover" reading still hold?**
**Yes — it holds up cleanly (as an untested hypothesis).** Block D is not a flipped piece of DNA, not a duplicated copy, and not a fast-mutating hotspot. It is a real, deeply split pair of sister DNA versions sitting in a gene desert with below-average local shuffling framed by a right-edge hotspot, and no strong sign of active selection.

---

## Check 1: Flipped or Copied DNA

### Prior work cited (not redone)
- **Stage T** (`followup/stageT/results/annot_tract_summary.json`): CRG 100-mer mappability mean **0.99974** (99.95% uniquely mappable, 0% < 0.1); RepeatMasker covers 20,139 / 34,260 bp (58.8%) with ordinary interspersed repeats (LINE 12,426 bp, SINE 3,298 bp, LTR 2,859 bp, DNA 918 bp, simple/low-complexity 638 bp).
- **Stage V** (`followup/stageV/results/stageV_chr10_sv.json`): 1000 Genomes Phase 3 integrated SV panel (Sudmant et al. 2015) — **0 inversions** within ±100 kb; max AFR haplotype $r^2$ with D = 0.0007.
- **Stage X** (`followup/stageX/results/stageX_30x_sv.json`, `stageX_30x_depth.json`): 1000 Genomes NYGC 30x SV panel & Illumina ensemble SV callset (Byrska-Bishop et al. 2022) — **0 inversions** within ±100 kb; max AFR genotype $r^2$ = 0.0357 (outside tract). Across 8 homD vs 9 noD 30x CRAMs: tract/flank depth ratio **0.996 vs 1.000** ($p = 0.48$), mean MAPQ **59.94 vs 59.94** ($p = 0.61$), discordant pairs **0.67% vs 0.65%** ($p = 0.54$), split (SA) reads **0.07% vs 0.08%** ($p = 0.96$), and **99.99%** D-allele purity across 83 markers in homD carriers.

### New Stage Z10 checks (`check1_sv_inv.py`, `results/check1_sv_inv.json`)
1. **UCSC Segmental Duplications (`genomicSuperDups`, hg19 & hg38):** **0** overlaps inside block D on both assemblies; nearest segmental duplication is **126,605 bp** away. UCSC hg38 `bismap100Quantitative` mappability mean = **0.99574**.
2. **Public SV & inversion catalogs (±100 kb around block D):**
   | Catalog / UCSC Track | Assembly | Total SVs (±100 kb) | Inside D | Inversions (±100 kb / in D) | Notes |
   |---|---|---|---|---|---|
   | 1000G Phase 3 SV (Stage V) | hg19 | 16 | 4 | **0 / 0** | Max AFR hap $r^2 = 0.0007$ |
   | 1000G NYGC 30x SV (Stage X) | hg38 | 39 | 10 | **0 / 0** | Max AFR geno $r^2 = 0.0357$ |
   | gnomAD-SV (`gnomadSvFull`) | hg19 | 41 | 11 | **0 / 0** | Only rare DEL/INS/BND (AF <= 1.1%) + 2 singleton mega-CPX (AF 4.6e-5) |
   | dbVar Common (Global / AFR / Byrska-Bishop / gnomAD / 1000G) | hg38 & hg19 | 3–18 | 0–2 | **0 / 0** | No inversions |
   | DGV Merged (`dgvMerged`) | hg38 | 96 | 28 | **0 / 0** | No inversions |
   *(Note: InvFEST web endpoint returned HTTP 403 from the box; all five accessible genome-wide SV/inversion catalogs above agree on 0 inversions.)*
3. **Stage X 1-kb edge bins (4 kb around each boundary, 8 homD vs 9 noD):** No excess discordant pairs (left 0.40% vs 0.51%; right 0.75% vs 0.72%) or split reads (left 0.01% vs 0.04%; right 0.06% vs 0.10%) at either edge.
4. **Direct 30x CRAM inversion-signature check (`chr10:64,660,000–64,704,000` hg38):**
   | Sample | Group | Paired reads | Same-strand (FF/RR) at L / R edge (±3 kb) | Pairs spanning 15–50 kb | Split (SA) reads linking L & R edges | Soft-clips >=15 bp at L / R (±1 kb) |
   |---|---|---:|---:|---:|---:|---:|
   | NA18504 | homD | 8,827 | **0 / 0** | **0** | **0** | 1 / 3 |
   | NA19324 | homD | 8,751 | **0 / 0** | **0** | **0** | 0 / 0 |
   | NA18923 | noD | 9,024 | 1 / 0 | 0 | 0 | 0 / 1 |
   | NA19385 | noD | 9,038 | 0 / 2 | 0 | 0 | 2 / 1 |

   A homozygous 34-kb inversion at ~30x coverage produces roughly 15–30 same-strand (FF/RR) pairs and split/soft-clipped reads right at each breakpoint. Seeing **0** FF/RR edge pairs and **0** spanning/edge-linking split reads in both homozygous D carriers cleanly rules out a 34-kb inversion.

---

## Check 2: Fast-Changing DNA & Ancestral Polarization

Using the **Ensembl REST API EPO primates multiple alignment** (GRCh38: *Homo sapiens*, *Pan troglodytes*, *Gorilla gorilla*; `check2_divergence_clock.py`, `results/check2_divergence_clock.json`):

### Human–Chimp and Human–Gorilla divergence
| Region (GRCh38) | Aligned bp (HC) | Human–Chimp ($d_{\text{HC}}$) | Human–Gorilla ($d_{\text{HG}}$) | Comparison |
|---|---:|---:|---:|---|
| **Block D full (34.3 kb)** | 34,091 | **0.974%** (332 diffs) | **1.684%** (575 diffs) | **21% slower** than 1.23% genome avg; **10th pct** on chr10 |
| Block D 0–5 kb | 4,992 | 0.861% | 1.788% | Slower than average |
| Block D 5–15 kb patch | 9,975 | 0.912% | 1.763% | Slower than average |
| Block D 15–34.3 kb core | 19,124 | 1.035% | 1.616% | 16% slower than genome avg |
| 20 flanking windows (±343 kb) | 34.3 kb each | mean **1.266%** (med 1.193%) | mean **1.640%** (med 1.590%) | Normal |
| 30 random chr10 windows | 34.3 kb each | mean **1.270%** (med 1.228%) | mean **1.685%** (med 1.617%) | Normal (IQR 1.059%–1.487%) |
| Published genome average | — | **1.23%** | ~1.65% | Chimpanzee Sequencing Consortium 2005 |

### Ancestral allele polarization at all 83 D-tagging marker sites
- **Chimp called:** 83 / 83 sites (**42** D ancestral, **41** Ordinary ancestral, 0 other).
- **Gorilla called:** 83 / 83 sites (**44** D ancestral, **38** Ordinary ancestral, 1 other).
- **Chimp + Gorilla consensus (80 agreeing sites):** **42** where **D** carries the ancestral ape letter and **38** where **Ordinary** carries the ancestral ape letter (3 ambiguous).
- Neither version is simply "the old one" while the other mutated rapidly — both branches accumulated roughly half (~40 each) of the 83 fixed differences separating them.

### Local-divergence-scaled age estimates (using Stage Z6 callable-site distances)
Because local $d_{\text{HC}}$ (0.974% full; 1.035% core) is *lower* than the 1.23% genome average (ratio 0.7918 full; 0.8417 core), scaling by local substitution speed makes the estimated split **older**, not younger:

| Pair | Diffs / 10 kb | Unadjusted pedigree clock ($\mu = 0.5\times 10^{-9}$) | Local-speed pedigree clock (scaled by $d_{\text{HC}}/1.23\%$) | Chimp-ratio clock ($T_{\text{HC,coal}} = 10$ Ma) | Strict chimp floor ($T_{\text{HC}} = 6.5$ Ma, no anc. diversity) |
|---|---:|---:|---:|---:|---:|
| **D vs Ordinary (full 34.3 kb)** | 33.17 | 3.32 Ma | **4.19 Ma** | **3.41 Ma** | 2.21 Ma |
| **D vs Ordinary (core 19.3 kb)** | 40.32 | 4.03 Ma | **4.79 Ma** | **3.89 Ma** | 2.53 Ma |
| **D vs Altai Denisovan (core 19.3 kb)** | 10.58 | 1.09 Ma | **1.30 Ma** | **1.06 Ma** | 0.70 Ma |
| Ordinary vs Vindija Neanderthal (full) | 10.86 | 1.11 Ma | 1.40 Ma | 1.14 Ma | 0.75 Ma |
| Within African D (full) | 2.09 | 0.21 Ma | 0.26 Ma | 0.21 Ma | 0.14 Ma |

Inside this stretch, D and Ordinary are **34% as different from each other as humans are from chimpanzees** (39% in the 19.3-kb core). Even under the strictest possible fossil lower bound, the split remains >2.2–2.5 million years old.

---

## Check 3: Rarely-Shuffled Spot & Selection Check

Using the **HapMap II GRCh37 genetic map** (all 22 autosomes via Beagle `plink.GRCh37.map.zip`), **UCSC hg19 `recombRate` (deCODE)**, and **1000 Genomes Phase 3 v5b chr10** (`check3_recomb_selection.py`, `results/check3_recomb_selection.json`):

### Local recombination (shuffling) rate
- **Inside Block D (`chr10:66,424,408–66,458,668`, 86 map markers):** **0.3319 cM/Mb** (total genetic length **0.01137 cM**).
  - **Chromosome 10 percentile:** **35.7th** (chr10 mean 1.370 cM/Mb, median 0.609 cM/Mb across 3,795 windows).
  - **Genome-wide autosomal percentile:** **39.6th** (genome mean 1.320 cM/Mb, median 0.520 cM/Mb across 77,642 windows).
- **Immediate flanks:** ±50 kb = **0.994 cM/Mb**; ±100 kb = **1.360 cM/Mb** (left 100 kb = **0.993 cM/Mb**, right 100 kb = **2.078 cM/Mb** — a local hotspot right at the right edge); ±250 kb = 1.066 cM/Mb; ±500 kb = 0.746 cM/Mb.
- **UCSC deCODE 1-Mb cross-check (`chr10:66–67 Mb`):** sex-averaged **0.516 cM/Mb** (female 0.720, male 0.304).
- **Interpretation:** Block D is **below average** (about a quarter of the genome mean), though not an extreme bottom-5% desert. Over the ~200–260 ka within-African age of D (~7,000–9,000 generations), 0.0114 cM corresponds to ~0.8–1.0 expected crossovers across the whole 34.3 kb, and the sharp hotspot immediately to the right (2.08 cM/Mb) naturally trims any longer ancestral block down to this 34-kb pocket.

### Balancing-selection check (1000G Phase 3 YRI & AFR + Stage W BetaScan)
| Statistic | Block D (34.3 kb) | Chr10 random 30 windows (mean / median) | Block D percentile |
|---|---:|---:|---:|
| **YRI Tajima's D** ($n = 216$ haps) | **-0.439** | -0.734 / -0.724 | 73.3rd |
| **AFR Tajima's D** ($n = 1,322$ haps) | **-0.918** | -1.391 / -1.367 | 86.7th |
| **YRI diversity $\pi$** (per 10 kb) | **13.61** | 9.63 / 9.10 | 90.0th |
| **Stage W BetaScan top-1% hits** (Siewert & Voight 2017) | **0 / 26 populations** | — | None in `66.35–66.65 Mb` |

Tajima's D remains **negative** in both YRI and AFR (not strongly positive as classic long-term balancing selection predicts), and BetaScan shows zero top-1% hits anywhere in the surrounding 300 kb. Elevated $\pi$ (90th percentile) simply reflects the presence of two deeply diverged DNA versions (13% D + 87% ordinary).

---

## Open Sources Cited
1. **UCSC Genome Browser REST API** (Kent et al. 2002, *Genome Res.* 12:996; `genomicSuperDups`, `gnomadSvFull`, `dbVar_common_*`, `dgvMerged`, `bismap100Quantitative`, `recombRate`): https://api.genome.ucsc.edu/
2. **gnomAD Structural Variants** (Collins et al. 2020, *Nature* 581:444; via UCSC `gnomadSvFull`).
3. **1000 Genomes Project Phase 3** (The 1000 Genomes Project Consortium 2015, *Nature* 526:68; Sudmant et al. 2015, *Nature* 526:75): https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/
4. **1000 Genomes NYGC 30x GRCh38 CRAMs & SV callset** (Byrska-Bishop et al. 2022, *Cell* 185:3426, ENA ERP114329): https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/
5. **Ensembl REST API EPO Primates Alignment** (Martin et al. 2023, *Nucleic Acids Res.* 51:D933): https://rest.ensembl.org/
6. **Chimpanzee Sequencing and Analysis Consortium** (2005, *Nature* 437:69; 1.23% genome-wide human–chimp divergence reference).
7. **HapMap II GRCh37 Genetic Map** (International HapMap Consortium 2007, *Nature* 449:851; Beagle `plink.GRCh37.map.zip`): https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/
8. **BetaScan top-1% scores** (Siewert & Voight 2017, *Mol. Biol. Evol.* 34:2996, doi:10.5281/zenodo.7842399; cited from Stage W).
