# Catalog follow-up checks (17 Dec 2026) — untested hypotheses

Follow-up to the genome-wide catalog (`../README.md`), answering the points raised in the AI Studio review. Everything here is an **untested hypothesis**, uses open data only, and was run in Python on the shared computer. No paid models or AI Studio calls were used.

New downloads for this stage: **1,932.0 MB** (cap 2 GB). Scratch was deleted afterwards, except the 286 MB Python environment (.venv), which is kept for reruns.

Chart: `catalog_followup_checks.png`

## Check 1 — long-read assemblies at the deepest stretches

We screened 28 stretches in HPRC Release 2 (232 people, 464 assembled copies) and HGSVC3: 17 deep archaic-matching stretches dated 4 Ma or older, the top 10 Tier-1 "neither" stretches, and MUC7 as a control. The 17 deep ones are 7 verified Denisovan-only, 5 matched to both archaics, 3 Neanderthal-closer (ancestral/mixed) and 2 Denisovan-closer (ancestral/mixed). No verified Neanderthal-only stretch is dated 4 Ma or older.

- **Inversions:** none is carried only by the people who have the stretch. The reverse-orientation pieces that turned up sit in big graph bubbles that start far outside the stretch, and non-carriers have them too (chr1:248.14 Mb and chr19:50.49 Mb). HGSVC3 has one inversion call of 1,199 bp near chr1:197.78 Mb, and none of the carriers there have it.
- **Insertions and deletions carried along with the stretch:** these are common. The biggest is a 19,019-bp deletion at the "neither" stretch chr6:78.87 Mb, found in all 17 carriers. Others: a 974-bp deletion at chr3:14.11 Mb (38 of 38 carriers), 286-bp and 320-bp changes at chr1:24.93 Mb, an 854-bp deletion at chr4:163.38 Mb, a 254-bp deletion at chr5:99.49 Mb, a 189-bp deletion at chr12:34.53 Mb, a 159-bp deletion at chr4:185.64 Mb, and 78-bp and 175-bp deletions at chr7:50.49 Mb. A linked indel can simply ride along with an old, different version of a stretch. But the 19-kb deletion, together with lots of missing assembly at chr6:78.87 Mb (146 missing sites per carrier), means that stretch should be treated with care.
- **Clean stretches (no linked indel):** chr4:77.28, chr4:53.35, chr7:88.16, chr10:83.13, chr17:45.27, chr10:57.46, chr4:77.32, chr14:41.65, chr8:14.24, chr14:88.85 and chr11:81.38 Mb.
- **chr10 block D:** it has no inversion and no indel. The HPRC graph shows one same-length "complex" bubble carried by all 19 carriers, which fits a stretch of different sequence rather than a structural change. The 19 carriers match the earlier Stage Z12 result exactly.
- **Slow-shuffling recheck with a family-based map:** we used the deCODE sex-averaged map (Kong et al. 2010, lifted to hg38 through stdpopsim). It is based on families, not on linkage patterns, but it is **not** the 2019 deCODE map, because that supplement could not be downloaded. On this map the deep stretches are only slightly slower than the genome: the 16 deepest have a median of 0.19 cM/Mb, which is the 42nd percentile of the genome, and 10 of 16 are below the genome median. All 71 clean archaic-matching stretches sit at the 47th percentile. So the earlier "deep stretches sit in slow-shuffling regions" pattern, seen on the HapMap map, is **weak and not confirmed** by the family-based map. Block D itself is still at 0.0 cM/Mb on the deCODE map.

## Check 2 — is the 34 : 20 Denisovan : Neanderthal ratio a filter bias?

We ran msprime shared-ancestry ("ancient leftover") simulations with the Stage Z11 history and the real sample sizes (1,322 African and 2,992 non-African copies, 1 Denisovan and 3 Neanderthals). There were 150 runs of 5 Mb per case, with and without 2% Neanderthal mixing into non-Africans, at 1.0 and 0.68 cM/Mb. Each deep stretch was classified with the catalog's own rules, under three outside-Africa rules: strict (at most 1.5%), relaxed (at most 10%) and no filter.

| case | Denisovan-type | Neanderthal-type | both |
|---|---|---|---|
| no flow, 1.0 cM/Mb | 8 | 5 | 23 |
| 2% Nea flow, 1.0 cM/Mb | 3 | 3 | 26 |
| 2% Nea flow, 0.68 cM/Mb | 24 | 22 | 99 |
| no flow, 0.68 cM/Mb | 16 | 22 | 103 |

- All three outside-Africa rules gave **identical** counts. No deep Denisovan-type or Neanderthal-type stretch had more than 1.5% of its copies outside Africa, so in this model the Africa-only filter does not throw away Neanderthal-matching stretches more often.
- The simulation gives roughly even Denisovan-type and Neanderthal-type counts. It does not produce a 34 : 20 lean toward Denisovan, and the counts are small.
- **Reading:** the filter-bias explanation is not supported by this model, but the model also does not explain why the real catalog leans Denisovan. The 34 : 20 ratio stays an open question. It does not change the main conclusion, because both counts are far below what a 1% mixing event would give.

## Check 3 — the 145 "neither" stretches

- **Tier 2 check** (primate outgroup, local human–chimp calibration, duplicated-region filter) on the 139 that had not been checked before: **127 verified deep**, 9 duplicated-region artifacts, 3 too shallow after calibration. With the 7 checked earlier (including MUC7), **134** "neither" stretches are verified deep.
- **Spread across African groups** (gnomAD HGDP + 1000 Genomes phased haplotypes; 133 scored, 1 had too few Africa-only markers):
  - Every stretch is found in **all 7** 1000 Genomes African subpopulations and in **at least 10 of 14** African groups.
  - The San carry 78 of 133 stretches, the Mbuti 103 and the Biaka 125. 65 stretches are found in all three hunter-gatherer groups.
  - Only one stretch (chr9:91.23 Mb, dated 2.2 Ma) is missing from all three, and it is common in the farming groups.
  - Outside Africa the stretches are essentially absent: 63 have a stray copy, and the highest frequency is 0.15%.
- **Signs of balancing selection (a version kept around because having two different versions helps):**
  - Tajima's D in Africans has a median of −0.74. It is positive at only 14 of 133 stretches, and never above 1.
  - D is higher than in Africans who lack the stretch (median −1.29), which is what you expect when a minority of people carry an old, different version.
  - Near immune, mucin or smell-receptor genes (within 50 kb): 6 of 134 ghost stretches, against 11 of 160 other catalog stretches (Fisher p = 0.46). That is no enrichment. No ghost stretch is near a smell-receptor gene.
- **Reading:** this is the "boring" outcome. The "neither" stretches are spread across Africa, including the deeply branching hunter-gatherer groups, and show no clear sign of balancing selection. That fits old leftovers shared by all Africans better than a version kept in one region.

## Extra chr10 block D checks

- **(a) Altai Denisovan data quality at block D** (`results/checkA_denisovan_quality.json`): the data are good. Mean depth is about 31–35×, 97% of called bases are at 20× or more, mean mapping quality is 35, and 93% of reads have mapping quality of at least 25, the same as the flanks. At the 95 marker sites, the Denisovan has the D version on **both copies** at 49 sites and on neither copy at 6; 40 sites are not listed in the VCF. Reads: 2,434 carry D and 540 carry the ordinary version. 73 sites have only D reads, 7 are mixed and 15 have only ordinary reads. So where the Denisovan has D it has it on both copies, but the match is partial, because some marker sites, mostly patches near the edges, carry the ordinary version.
- **(b) How often block-D-like stretches appear in the shared-ancestry simulations** (`results/checkB_blockD_ages.json`): deep Africa-only stretches in the simulations are dated about 2.3–3.4 Ma on the simulation's clock. **None** reached block D's level of difference. Block D has 34.2 differences per 10 kb between the D version and the ordinary version. The most divergent simulated stretch had 29.4, and on the slow 0.68 cM/Mb map the most divergent Denisovan-type Africa-only stretch had 29.0. So in 750 Mb per case, a 34-kb stretch as old and as Denisovan-only and Africa-only as block D came up **0 times**. Block D is at the far tail of plain shared ancestry in this model, although the model did produce many younger deep stretches.
- **(c) Selection and regulatory scan** (`results/checkC_blockD_selection.json`):
  - Tajima's D across hg19 chr10:66.30–66.60 Mb, in 10-kb windows: inside block D, all Africans score **−0.92**. That is a bit higher than the surrounding windows (mean −1.25), but still negative.
  - Africans without the D version score −1.63, and non-Africans −1.71.
  - By African group, block D scores YRI −0.44, ESN −0.20, GWD −0.40, MSL −0.55 and LWK +0.03. It is higher than most nearby windows in ESN, GWD and LWK.
  - The mild rise is what a minority old version produces by itself. There is no clear sign of balancing selection.
  - ENCODE3 lists **one** candidate regulatory element inside block D: EH38E1473474 (hg38 64,690,317–64,690,644), a possible distant enhancer. The earlier Stage Z7 check found 7 ENCODE4 elements. No protein-coding gene overlaps the block.

## Does anything change the paper's conclusions?

No conclusion is overturned. Two earlier supporting points are weaker than they looked:
1. The slow-shuffling (coldspot) pattern is not confirmed on the family-based map.
2. Several deep stretches carry linked insertions or deletions, although none carry an inversion.

The "neither" stretches look like pan-African old leftovers. Block D's Denisovan match is real and on both copies where present, but partial.

## Sources (open data)
- 1000 Genomes Phase 3: 1000 Genomes Project Consortium, Nature 2015.
- HPRC Release 2: Liao et al., Nature 2023, and the HPRC Release 2 data.
- HGSVC3: Logsdon et al. / Ebert et al., HGSVC phase 3, 2024.
- deCODE map: Kong et al. 2010, via stdpopsim.
- Altai Denisovan: Meyer et al., Science 2012, MPI-EVA.
- gnomAD HGDP + 1000 Genomes phased haplotypes: Koenig et al. 2024; HGDP: Bergstrom et al. 2020.
- ENCODE candidate regulatory elements, via UCSC.
- NCBI RefSeq genes, via UCSC.
