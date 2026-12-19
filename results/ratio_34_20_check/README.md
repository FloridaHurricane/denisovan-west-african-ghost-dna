# Controls on the 34:20 Denisovan-matching vs Neanderthal-only split (19 Dec 2026)

**Status:** Untested hypothesis work for paper v4.0 (Section 3.19, Figure 21). Stored catalog results only; nothing downloaded.

## Files
- `summary.json`, `summary.tsv`: outside-Africa cutoff ladders, callable-site counts, and distance-rule classifications.
- `d2_per_locus_distance_rule.tsv`, `d2_site_level_34.tsv`: per-stretch classifications and site-level archaic calls for the 34.
- `ratio_34_20_check.png`: Figure 21.
- `scripts/run_ratio_check.py`: analysis script.

## Result
Altai Denisovan, Vindija and Altai Neanderthal are each callable at 931 of 1,469 derived diagnostic sites of the 34. Distance comparisons on jointly callable bases give 34 vs 20 against Vindija (two-sided exact binomial p = 0.076), 34 vs 19 against Altai Neanderthal (p = 0.053), and 33 vs 21 against the nearer of the two (p = 0.134). Relaxing the second-stage block-level outside-Africa cutoff leaves 34/20/15/134 unchanged. Relaxing the first-stage 0%-outside-Africa window-picking filter yields 4,394-7,606 candidate windows, of which 4,159-7,108 were never scored against archaic genomes.
