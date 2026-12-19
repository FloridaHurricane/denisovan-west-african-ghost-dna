# Path 1 flanking recombination maps and short-patch gene conversion (19 Dec 2026)

**Status:** Untested hypothesis work for paper v4.0 (Section 3.18, Figure 20). Free local Python (msprime 1.4.5) only; nothing downloaded.

## Question
Do the real recombination maps around the 34 Denisovan-looking stretches, whose +/-200 kb flanks recombine faster than their cores, plus short-patch gene conversion, close the unbroken-length gap of the 250 ka single-pulse ghost model?

## Note
The locked fixed-rate baseline (0.411 cM/Mb; all-types medians 114.8 kb at 1.5% and 99.8 kb at 3%) already included full gene conversion (5.9e-8 initiation, 100 bp tracts). The no-gene-conversion runs here are new.

## Files
- `summary.json`, `summary.tsv`: per-condition counts and caller-measured and true underlying span medians.
- `empirical_flank_maps.json`: core and flank recombination rates of the 34 stretches (pyrho YRI, deCODE 2010, deCODE 2019).
- `path1_gc_hotspot_check.png`: Figure 20.
- `scripts/`: segment builder, map profiler, simulator, scoring and true-span helpers, summarizer, output writer. Per-condition result files (~45 MB) stay on the working computer.

## Result
On the real pyrho map at the 34 stretches with gene conversion (2e-8, 300 bp), caller-measured all-types medians are 123.8 kb (1.5%) and 106.9 kb (3.0%): 1.76x / 1.52x the long-read median of all 34 (70.3 kb). True underlying ghost spans are about 20-30% shorter than caller-measured spans on the fixed-rate runs (66-77 kb), but on the real flanking maps with gene conversion they remain 101.6 / 90.5 kb (1.44x / 1.29x). Flanking hotspots plus gene conversion do not close the caller-matched length gap.
