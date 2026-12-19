# Long-read lengths and regional spread of the Denisovan-looking stretches (19 Dec 2026)

**Status:** Untested hypothesis work for paper v3.6 (Section 3.17, Figure 18). Open data only.

## Questions
1. Are the ~60 kb unbroken lengths of the 34 Denisovan-looking stretches shortened by short-read phasing or stitching errors?
2. Are the 8 real stretches at 10-15% African frequency confined to one African region?

## Method
- Long-read lengths: small byte-range slices of the HPRC Release 2 Minigraph-Cactus v2.1 GRCh38 phased VCF (pgbi) around each of the 34 loci (~102 MB streamed in total, including probes). Short-read lengths come from the gnomAD HGDP + 1000 Genomes phased haplotypes used for the catalog.
- Paired comparison: the same 222 individuals in both panels, identical carrier labels and the same length rule (`longread_length_kb_same_people_same_labels` vs `shortread_HPRCshared_subset_kb`).
- Regional spread: deep-copy frequencies per group from `catalog/denisovan_origin` for YRI, ESN, GWD, MSL, LWK, San, Mbuti and Biaka.

## Files
- `summary.json`: all summary numbers.
- `longread_lengths_34.tsv`: per-locus short-read and long-read lengths, ratios and carrier counts.
- `freq_10_15_regional.tsv`: per-locus frequencies by African group.
- `labeltransfer_lengths.json`: paired same-people length results.
- `longread_and_regional_check.png`: Figure 18.
- `scripts/`: slice fetcher, length measurement, label transfer, regional table, and output writer. Scripts use absolute paths from the original working computer.

## Result
- All 34 loci have African carriers in HPRC (5-46 copies each).
- Paired medians: short-read 64.6 kb vs long-read 70.3 kb; median ratio 1.00. 18/34 identical, 16/34 longer in long reads (up to 1.81x), 0 shorter; paired Wilcoxon p = 0.0004.
- 12 ultra-deep (>= 34.15) stretches: 67.6 vs 79.3 kb (ratio 1.19); chr10 block D 64.5 -> 77.1 kb; SLC9A9 34.0 -> 44.9 kb. 8 stretches in the 10-15% band: median ratio 1.00.
- No ~60 kb stretch doubles to ~120 kb, so short-read phasing/stitching errors do not explain the ~2x simulated-vs-real length gap.
- Regional: 8/8 band stretches at >= 5% in all five 1000G African populations, 4/8 at >= 10% in all five; median East/West ratio 0.85; median max/min 1.75; highest population YRI 2, GWD 2, MSL 2, LWK 2; 8/8 in at least one hunter-gatherer group (San, Mbuti, Biaka), 3/8 in all three. This argues against a recent localized drift spike in one region.
