# Stage Y2: which of the 16 special spots look Denisovan, and how odd is that vs random spots?

**Everything here is an untested hypothesis.** It uses open data only, free local Python, and "ghost group" language (not "species"). Date: 17 Dec 2026.

## Plain-English answer
1. **Of the 16 special spots, 14 have an Africa-only (or Papuan-type) block of DNA that matches the Denisovan.** 11 match almost letter-for-letter like block D (about 2% of variable spots differ from the Denisovan, versus 6-19% for ordinary people there). 3 more match the Denisovan but only over a short stretch (under 25 variable spots to check, so weaker).
2. **How many look like the Neanderthal instead? None on their own.** Neanderthal-like blocks exist at 4 spots (chr2:140.0, chr2:213.5, chr9:118.1, chr17:39.0), but always next to a Denisovan-like block, and 3 of the 4 rest on few variable spots.
3. **How many are a deep branch that is neither? One (chr11:127.7).** Its odd block is 7x more different from ordinary DNA, carried by 9% of Africans, and sits about as far from the Denisovan (6.2%) as from ordinary people (8.7%). One more spot (chr10:64.75, next to D) has no block that is 2x more different at all.
4. **Random spots (40 windows, same method): odd Africa-only blocks are common (11/40, 28%; plausible range 16-43%).** Block-shaped oddness alone is therefore not special. What is rare is a near-perfect Denisovan match: **1 of 40 random spots (chr2:194.4 Mb) vs 11 of 16 special spots** (Fisher p about 3e-7, but see the caveat below).

Caveat that matters: the 16 spots were picked partly because they looked Denisovan-like (TRACE "driver" windows), so panel A is partly built in. Panel B (random spots) is the fair test, and it says the match is rare by chance, not that it proves anything about where the DNA came from. With only 40 random windows, the random rate of 1/40 could really be anywhere from about 0.4% to 13%.

## Table (best Africa-only / Papuan-type block per spot)
Tiers: **solid** = Denisovan-like near letter-for-letter (block differs <= 6%, and at least half as many differences as with Vindija) with >= 25 block-defining variable spots; **short** = same but < 25 spots.

| Spot (hg38 Mb) | Result | Notes |
|---|---|---|
| chr10:64.7 block D | solid | Stage T: 2.6% vs ordinary 13% (Vindija 14.3%) |
| chr1:153.5 | solid | n=68 copies, 4.6% of Africans, 31 kb, 52 spots, Denisovan 2.3% vs 13.8% |
| chr2:140.0 | solid | n=139, 8.7% of Africans, 27 kb, 34 spots, 1.9% vs 7.1% (also a Eurasian Neanderthal-like block) |
| chr2:213.5 | solid | n=22 (5.6x), 39 kb, 36 spots, 2.0% vs 8.2% (a bigger block n=386 is Neanderthal-like, only 10 spots) |
| chr5:35.5 | solid (Papuan-type block) | n=20, Papuan 14/34 haplotypes, 30 spots, 2.1% vs 6.2%; the Africa-only block there is a deep branch |
| chr9:117.9 | solid (Papuan/South Asian block) | 79 spots, 0.6% vs 19.3%; the Africa-only block is only weakly Denisova-leaning |
| chr9:118.1 | solid | Africa-only n=36 (59 spots, 2.8% vs 8.7%) and Papuan-type n=22 (47 spots, 0.2% vs 12.4%); also a Neanderthal-like Africa-only block (n=141, 31 spots) |
| chr10:120.7 | solid | several small Africa-only blocks (n=15-117), 8-13 kb tracts, 31-35 spots, about 2-4% vs 16-17% |
| chr15:60.1 | solid | n=71, 4.4% of Africans, 28 kb, 53 spots, 2.0% vs 8.1% (6 other blocks there are deep branch) |
| chr20:6.4 | solid, Africa-mostly | n=470 copies, 26% of Africans but also 10/3,018 outside Africa; 13 kb, 32 spots, 1.3% vs 19% |
| chr21:24.8 | solid, very rare, Africa-mostly | n=11, 0.7% of Africans, 28 kb, 36 spots, 2.1% vs 7.8% |
| chr5:105.1 | short | n=353, 22% of Africans, only 5.8 kb, 14 spots, 2.0% vs 13.6% |
| chr15:59.7 | short | n=89, 12 kb, 21 spots, 4.6% vs 12.6% (the other 4 blocks there are deep branch) |
| chr17:39.0 | short | n=179 (10.9% of Africans), 19 kb, 19 spots, 2.0% vs 11.2% |
| chr11:127.7 | deep branch | strongest block in the whole scan (7.0x), 9.1% of Africans, 34 kb, 6.2% from Denisovan vs 8.7% ordinary |
| chr10:64.75 (next to D) | none | no block 2x or more different |

Full per-block numbers: stageY2/results/stageY2_block_archaic.json and stageY2_tally.json.

## Random-spot baseline (40 windows, same detector)
- 40 random 40-kb hg38 windows (seeded, uniform over chr1-22 weighted by length, 3 Mb off the chromosome ends, 1 Mb away from every special spot). 5 candidates were skipped because they did not lift cleanly to hg19 (needed for the archaic files) or had a break in the alignment; windows were also screened to a similar amount of data per 40 kb as the special spots (BCF chunk size). Special spots were cut to the central 40 kb so the sizes match. Variable sites per window: special 828-1,174, random median 956 (32 of 40 fall in the special-spot range).
- Archaic "callable" share (proxy for mappability) was 36-77% (median 69%) at the special spots and 32-72% (median 60%) in the 11 random windows where we fetched archaic data. Slightly lower in the random ones.

| Test (per window) | 16 special spots | 40 random spots | Fisher p (all / diversity-matched) |
|---|---|---|---|
| Africa-only block >= 2x more different | 13/16 (81%) | 11/40 (28%; 16-43%) | 0.0003 / 0.0007 |
| same, with the Stage Y looser outside-Africa rule | 14/16 | 11/40 | 0.00006 / 0.0001 |
| Africa-only block >= 3x | 10/16 | 4/40 (10%) | 0.0001 / 0.0006 |
| Africa-only block >= 3x and >= 25 kb long, >= 20 spots (D-like shape) | 9/16 | 3/40 (8%) | 0.0002 / 0.0009 |
| Papuan-type or other non-African block >= 2x | 5/16 | 2/40 | 0.016 / 0.012 |
| Block matches Denisovan almost letter-for-letter (>= 25 spots) | 11/16 | 1/40 (2.5%) | about 3e-7 |

Of the 3 random windows with a D-like shape, only one (chr2:194.4 Mb, 3 blocks, Denisovan 1.3-2.9% vs 9-17%) matches the Denisovan; the other two (chr2:43.7, chr19:9.5) differ from both archaic genomes about equally (deep branch), and chr14:49.4 has a big block that is even farther from both. Archaic data was fetched only for the 11 random windows that had an Africa-only block (the others cannot have a Denisovan-like Africa-only block).

## Method
- Same detector as Stages T and Y: phased haplotypes (1000G 2,478 + HGDP 899 samples), unique-haplotype clustering with the cut 0.0244 x number of variable sites, blocks of >= 8 copies, "times more different" = average difference between block copies and non-members divided by the typical difference between two non-members. Qualifying: ratio >= 2, n <= 700. Kind: Africa-only (>= 1% of Pan-African copies, <= 0.2% of non-African), non-African, otherwise shared.
- Archaic comparison: fraction of block-vs-archaic differences at the called variable sites inside the block's tract, versus 200 random ordinary African and 200 ordinary non-African copies. Verdict rule: Denisovan-like if block <= 0.40 x ordinary and <= 0.5 x its Vindija value (near letter-for-letter if <= 6%); Neanderthal-like the same with Vindija; Denisova-leaning (weak) if <= 0.70 x ordinary and below Vindija; else deep branch.
- Limits: diagnostic spots per block range 2-96; some tracts are cut by the 40-50 kb window; ordinary baselines differ by spot; Vindija and Altai calls are snpAD genotypes (some sites missing, chr17:39.0 has only 334 of 934 called). "Deep branch" means neither archaic genome explains it, not that it is a new ghost group. Old shared ancestral DNA, selection and reduced recombination can all give odd blocks. All of it is an untested hypothesis.

## Downloads (exact, from stageY2/bytes_Y2.log, 163 requests)
- **Stage Y2 total: 96,294,159 bytes = 96.29 MB** (cap 200 MB; per-request cap 4 MB, stage cap 195 MB enforced in code before every request; nothing came close).
- Archaic Altai + Vindija for the 15 loci: about 37.6 MB. Random haplotype slices (40 windows): about 19.3 MB. Archaic for 11 random windows: about 24.8 MB. Indexes, headers, pysam wheel (3.97 MB approx): about 14.6 MB.
- Cumulative: about 45.63 GB + 0.096 GB = about 45.73 GB of 75 GB.
- CPU: <= 2 threads, one process; RAM well under 1.5 GB; scratch 40 MB before cleanup (deleted, including the 40 random haplotype slices, which are cheap to refetch with the same seed).

## Sources
- gnomAD HGDP+1KG phased v2 (GRCh38): Koenig Z et al. 2024, Cell Genomics 4:100484. HGDP: Bergstrom A et al. 2020, Science 367:eaay5012. 1000 Genomes: 1000 Genomes Project Consortium 2015, Nature 526:68.
- Altai Denisovan: Pruefer K et al. 2014, Nature 505:43. Vindija 33.19: Pruefer K et al. 2017, Science 358:655 (MPI-EVA). hg38-to-hg19 chain: UCSC Genome Browser.
- TRACE driver windows: Zhang et al. 2026, Science 393, doi:10.1126/science.aef8874 (Zenodo 10.5281/zenodo.19685110, CC-BY-4.0), as used in Stages R-Y.
- Code: followup/stageY2/ (ylib2.py guard, detector.py, analyze_arch.py, baseline_*.py, summary.py, plot_tally.py). Plot: stageY2_13loci_baseline.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*.

## What to do next (free, small)
(a) A bigger random baseline (200+ windows, about 100 MB) to pin down the 1/40 rate; (b) test the 3 weak "short" spots and chr11:127.7 with the 30x depth approach used for D; (c) the older queue (hmmix, wider tract shape).
