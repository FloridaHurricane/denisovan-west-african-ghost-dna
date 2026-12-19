# Where did the Denisovan-looking stretches in African DNA come from? Four checks on the 34 stretches (18 Dec 2026). Untested hypothesis

**Status: untested hypothesis work, not yet peer-reviewed or independently confirmed.**

Three ideas are compared: **Path 1**, a deep ghost group that passed these stretches to both Africans and Denisovans; **Path 2**, an early split and later reunion of African groups (the structured-ancestry models of Ragsdale 2023 and Cousins et al. 2025); **Path 3**, old versions that survived straight through on the main human line. These checks cannot prove any path; they only show which way the evidence leans.

## Check 1: shared new letters and the split-time clock

- Across all 34 stretches, the African deep copies and the Altai Denisovan share **721 new** letters (letters changed since the split from apes) and **759 old ape-like** letters. So about half (48.7%) of the shared letters are new.
- Estimated time since the African deep copy and the Denisovan copy split: median **1.25 Ma** (ape-calibrated; range 0.20-3.56 Ma). **18** stretches are over 1.2 Ma, **14** are 500 ka-1.2 Ma, **2** are under 300 ka.
- Per-stretch lean: 22 lean Path 2, 8 show Path 1 clues, 3 mixed, 1 unclear.
- chr10 block D: 18 shared new vs 30 shared old ape-like letters; African-Denisovan split about **1.83 Ma**.

## Check 2: scissors test (length and ends of the matching piece)

- Median matching length about **41.5 kb** in Africans and **39 kb** in the Denisovan. 24 of 34 African pieces are 50 kb or shorter.
- Ends: both ends similar in 26 of 34, one end similar in 7, both different in 1. In 13 of the 26, a shared end sits next to a DNA cut-here (recombination hotspot), so this check alone cannot settle it. The Denisovan edge can only be seen where deep and ordinary African copies differ, so shared ends are partly built in.
- chr10 block D: about 34 kb in both, both ends similar, one shared end on a hotspot.
- No stretch showed Path 1 clues on both Check 1 and Check 2.

## Check 3: Neanderthals and an ancient African

- Neanderthals (Vindija 33.19, Altai, Chagyrskaya 8): the deep copy is fully present in **0 of 34**. It is missing in all three for **32 of 34** (including chr10 block D and all 8 Check 1 Path 1 clue stretches); 2 are partial matches (chr5:29,626,000 and chr6:127,044,000). Median match to the deep copy: Denisovan 0.88, Neanderthals 0.017-0.022.
- Ballito Bay A (South African hunter-gatherer, about 2,000 years ago) clearly carries the deep copy at **6 of 34** stretches, including chr10 block D (96-97% match) and chr13:105,866,000. One person has only two copies, so "not seen" is weak evidence of absence. Mota and Shum Laka were not checked.
- All **34 of 34** stretches are found in all five West and East African groups checked (YRI, ESN, GWD, MSL, LWK) and in at least one hunter-gatherer group (San, Mbuti, Biaka). A spread across Africa fits an ancient Africa-wide origin better than a late, local event.

## Check 4: northern vs southern Denisovans

- No southern Denisovan genome exists, so living Oceanians (28 HGDP Papuan and Bougainville people, 56 copies) stand in for southern Denisovan ancestry.
- The African deep copy shows up in Oceanians (2 or more copies) at **7 of 34** stretches, including chr13:105,866,000 (12 copies). Those Oceanian copies match the Altai (northern) Denisovan at 90-100% of the tell-tale letters, so they look like the same DNA.
- **20** stretches, including chr10 block D, are seen in Africans and the Altai Denisovan but not in Oceanians or East/South Asians. Not seeing a stretch is weaker evidence, because DNA from Denisovans is only a few percent of a Papuan genome. 4 stretches are in East/South Asians but not Oceanians; 3 have only a weak Denisovan match.

## Overall

Taken together, the four checks lean toward old shared leftovers (Path 2 or Path 3) rather than a deep ghost group (Path 1), but this remains an untested hypothesis.

## Sources (open data)

- gnomAD HGDP+1KG phased haplotypes v2 (GRCh38): Koenig et al. 2024; Bergstrom et al. 2020, *Science* 367:eaay5012; 1000 Genomes Project Consortium 2015.
- Altai Denisovan, Vindija 33.19 and Altai Neanderthal VCFs: MPI-EVA, https://cdna.eva.mpg.de/neandertal/Vindija/VCF/ (Meyer et al. 2012; Prufer et al. 2014, 2017).
- Chagyrskaya 8 BAM: MPI-EVA, https://cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/ (Mafessoni et al. 2020, *PNAS*).
- Ballito Bay A BAM: ENA ERR2126376 (Schlebusch et al. 2017, *Science* 358:652).
- deCODE 2019 recombination map (Halldorsson et al. 2019, *Science* 363:eaau1043), for hotspot ends.
- TRACE Zenodo tables (Zhang et al. 2026, *Science* 393, doi:10.1126/science.aef8874; Zenodo doi:10.5281/zenodo.19685110), for a cross-check column.
- Downloads for Checks 3 and 4: about 175 MB (streamed slices). The streamed windows, scratch files and BAM index are not stored here.

## Files

- `fetch_windows.py`: streams +/-300 kb around each stretch (modern haplotypes and Altai Denisovan).
- `analyze_denisovan_origin.py`, `write_outputs.py`, `plot_summary.py`: Checks 1-2; `denisovan_origin_34.tsv`, `summary_step1_step2.json`, `denisovan_origin_step1_step2.png`.
- `fetch_archaic_core.py`, `fetch_bam_core.py`, `prep_step34.py`: core-window archaic and ancient data.
- `analyze_step3_step4.py`, `summarize_step3_step4.py`, `plot_step3_step4.py`: Checks 3-4; `denisovan_origin_step3_step4.tsv`, `summary_step3_step4.json`, `denisovan_origin_step3_step4.png`. (In this repo copy, `plot_step3_step4.py` reads and writes next to itself.)
