# TRACE Zenodo archive vs our catalog of deep Africa-only stretches (18 Dec 2026). Untested hypothesis

**Status: untested hypothesis work, not yet peer-reviewed or independently confirmed.** This is the first step of Hypothesis 1 ("subtract the ghost stretches that TRACE assigns to all humans, then see what is left"): it measures how much the TRACE stretches and our catalog overlap. It is **not** a rerun of the Durvasula & Sankararaman 2020 test.

## Data (open)

- Zhang B, Biddanda A, Johnson R, O'Dushlaine C, Moorjani P (2026). Recovering signatures of archaic hominin introgression using ancestral recombination graphs (TRACE). *Science* 393, doi:10.1126/science.aef8874.
- TRACE data: Zenodo record "Trace_data", doi:10.5281/zenodo.19685110, file `trace_zenodo.tar.gz` (1,761,202,686 bytes, md5 `098206d1efcf48c446996398a34932be`, verified), license CC-BY-4.0. Coordinates are GRCh38/hg38; 22 autosomes only.
- Our catalog: [catalog/results/catalog_full.tsv](../catalog/results/catalog_full.tsv) (34 Denisovan-looking, 20 Neanderthal-only, 15 both) plus [catalog/followup/results/check3b_neither_freq.jsonl](../catalog/followup/results/check3b_neither_freq.jsonl) (134 verified deep "neither" stretches) = **203 stretches**. The merged list is `catalog203.tsv`.
- Coordinate check: UCSC hg19-to-hg38 chain via pyliftover. 199 of 203 stored hg38 coordinates were consistent; the catalog-stored hg38 coordinates were used for all 203.

The 1.4 GB extracted archive and the slimmed per-population tables are **not** stored here. To reproduce, download the Zenodo tarball, extract it, and run `slim_tables.py` to rebuild `slim/`.

## What was measured

TRACE labels each archaic-looking segment on each haplotype as NEA, DEN, Ghost or NONE. Shared "all-human" ghost stretches were defined as 1-kb bins where every one of the six TRACE groups (wAFR/YRI, eAFR/LWK, EUR/GBR, EAS/CHB, SAS/ITU, OCN/Oceania) has at least one Ghost-labelled haplotype (and, as a stricter version, at least 2%, 5% or 10% of its haplotypes). These sets match the ones built on 16 Dec exactly (24,820 / 5,327 / 1,646 / 554 bins).

## Results

- **Very little overlap with the shared all-human ghost set.** Only **1 of the 34** Denisovan-looking stretches overlaps the shared all-six-groups ghost set at all, and only **3 of all 203** catalog stretches do. Subtracting that set would leave 33 of 34 Denisovan-looking stretches and 200 of 203 catalog stretches.
- Sensitivity checks remove only a few more: requiring ghost in five groups (Oceania not needed) removes 3 of 34; counting any archaic label (Ghost, NEA or DEN) in all six groups removes 4 of 34.
- **chr10 block D** (hg38 chr10:64,664,651-64,698,911) is **not** inside the shared all-six-groups ghost set (0 of 35 bins), because Oceania has no TRACE tract there. It is inside the five-group set. At block D, TRACE labels 14 of 216 wAFR haplotypes as Ghost and 6 as DEN; Ghost labels also appear in eAFR (8 of 198), EUR (5 of 182), EAS (1 of 206) and SAS (51 of 204, 25%).
- Of the 34 Denisovan-looking stretches, by Ghost-haplotype geography: 16 Africa-only, 9 in Africa and outside Africa, 9 with no Ghost haplotype covering at least half the stretch.
- A shift (placement) null test found no enrichment of the catalog in the shared ghost set beyond chance (for the 34: 1 observed vs 0.61 expected, p = 0.46).

## Caveats

- TRACE recall is incomplete (about 50% in the preprint), so "no TRACE tract" is not evidence of absence.
- TRACE sometimes labels the same stretch DEN or NEA instead of Ghost (6 wAFR haplotypes at block D are labelled DEN), so Ghost-only sets undercount shared archaic stretches.
- Overlap is counted on 1-kb bins; catalog stretches are 20-34 kb.
- Our catalog stretches are Africa-only by construction, while TRACE labels haplotypes inside its recombination graph; the two meanings of "shared" differ.

## Files

- `slim_tables.py`: slims the TRACE per-haplotype tables.
- `build_catalog203.py`: builds `catalog203.tsv` from the catalog files in this repo.
- `overlap_trace_catalog.py`: overlap of each catalog stretch with the TRACE sets; writes `results/catalog203_trace_overlap.tsv`.
- `blockD_and_summary.py`: block D detail (`results/blockD_trace_detail.json`).
- `classify_and_null.py`: geographic classes and shift null (`results/classify_null.json`, `results/sets_check.json`).
- `summarize.py`: `results/trace_overlap_summary.json` and the chart `results/trace_overlap.png`.
- Scripts use relative paths from this folder, except `build_catalog203.py` and one catalog path in `summarize.py`, which point to `/workspace/ghost-dna/...`.
