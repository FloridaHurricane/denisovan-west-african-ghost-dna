# Stage Z8: Testing 11 Suggested Candidate Stretches Against chr10 Block D

**Everything here is an untested hypothesis.** All work uses openly licensed public data, mainstream scientific framing, and free local Python on the shared box. Date: 17 Dec 2026.

## Plain-English verdict
**None of the 11 suggested DNA regions look like chr10 block D.**

At chr10 block D (our reference from Stage Z6), an Africa-only stretch (13% of African copies, 0% outside Africa) sits about 4.2 million years away from ordinary Africans and Neanderthals, yet matches the Siberian Denisovan closely (2.4 million years across the full stretch; 1.1 million years in the clean core) with **17 shared new mutations** found only in the African stretch and the Denisovan (0 with Neanderthals).

Across all 11 candidate regions we tested with the exact same pipeline:
1. **Zero regions** show that Africa-only + Siberian-Denisovan-only + deep-split pattern.
2. **Positive control worked (MUC7, Xu et al. 2017):** Our scanner found the exact published 31-kb Africa-only stretch (3.1% in Africa, 0% outside Africa) with a ~4.3-million-year split from ordinary Africans — just as old as chr10 block D — but it matches **neither** Denisovans nor Neanderthals (47 new mutations unique to Africa, only 2 shared with Denisovan). That confirms our pipeline cleanly separates an unknown African ghost branch (MUC7) from a Denisovan-matching branch (chr10 D).
3. **One surprise mirror image (KCNIP4, Durvasula & Sankararaman 2020):** Found a 31.9-kb Africa-only stretch (9.2% in Africa, 0% outside Africa) that sits ~2.2 million years from ordinary Africans and the Denisovan, yet closely matches the **Vindija Neanderthal** (714,000 years; **23 shared new mutations** with Neanderthals only, 0 with Denisovan). Meanwhile, ordinary Africans there sit right next to the Denisovan (751,000 years). That is the exact mirror image of chr10 block D — pointing to ancient shared-trunk leftovers where both ancient DNA versions survived, rather than a Denisovan-specific story.
4. **Literature checks caught two AI-suggestion errors:**
   - **Durvasula & Sankararaman (2020, Sci. Adv., Table 1):** NF1, HSD17B2, and KCNIP4 are real Table 1 genes. **MTBP (chr8) does NOT appear anywhere in the paper** — the actual Table 1 gene is **MTFR2 (chr6)**. We tested both; neither looks like chr10 block D.
   - **Hammer et al. (2011, PNAS, Table 1):** The paper's three autosomal loci are **4qMB179** (band 4q34.3, not 4q32.1), **13qMB107** (13q33.2, not 13q32.3), and **18qMB60** (18q21.33). Xp21.1 was from an earlier study (Garrigan et al. 2005, Genetics) and only cited in the Discussion. We tested Hammer 2011's flagship locus 4qMB179 using its exact coordinate from the paper (hg18 chr4:179,598,847 -> hg38 chr4:178,440,699) and replicated its rare Africa-only deep branch (1.1% in Africa, 0% outside Africa, ~2.1 million years old, 12 unique new mutations, matching neither Denisovan nor Neanderthal). Exact base-pair coordinates for 13qMB107, 18qMB60, and Xp21.1 were not in the open PMC main text (the original lab spreadsheet link is offline), so we did not guess them.
5. **Confounder controls behaved as expected:**
   - **HLA-A and HLA-B (immune genes on chr6p21):** Extreme ancient diversity (~6.0–10.7 million years) between **all** groups — everybody is far from everybody else, with no tight Denisovan match. At chr10 block D, ordinary Africans look completely normal (~1.0–1.4 million years) and only the African D + Denisovan pair sits far away together.
   - **APOL1 (chr22):** Recent African selection (~55,000 years, 0 shared new mutations), not ancient archaic DNA.
6. **Non-archaic comparison (chr11:127.7 Mb from Stage Y2):** Confirmed as a 34.4-kb Africa-only stretch (9.1% in Africa, 0% outside Africa) with a moderate split (~1.76 million years from ordinary Africans). It leans slightly toward Denisovan (9 shared new mutations vs. 1 with Neanderthal), but its Denisovan distance (1.46 million years) is almost as large as its ordinary African distance (1.76 million years) — much weaker than chr10 block D.

## Per-region results table (all split ages in thousands of years, ka)
- **Clock:** Exact Stage Z6 callable-letter molecular clock (0.5e-9 changes/letter/year; fossil ages: Altai Denisovan 65 ka, Vindija Neanderthal 52 ka, Altai Neanderthal 122 ka). Both **calibrated** (scaled by local human-chimp difference hc_fac = d_hc / 0.0123) and **uncalibrated** ages are shown.
- **39-window random baseline (Stage Z6):** Ordinary Africa vs. Ordinary Africa median 822 ka; Ordinary Africa vs. Denisovan median 1,400 ka (max 3,560 ka); Ordinary Africa vs. Vindija median 1,400 ka (max 3,790 ka).
- **Ballito Bay A:** ~1,900-year-old South African boy (ERR2126376, Schlebusch et al. 2017 Science).

| Region | Category | Block (hg38) | Block (hg19) | Len (kb) | AFR % | OOA % | Callable bp (hc) | Closest archaic | B-OrdA cal (uncal) | B-Den cal (uncal) | B-Vin cal (uncal) | B-Alt cal (uncal) | OrdA-Den cal | Shared new muts (Den-only / Nea-only / Unique) | Rank vs 39 random (B-OA / OrdA-Den) | Ballito Bay A | Verdict |
|---|---|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|---|---|---|
| **chr10 block D (ref)** | Stage Z6 reference | chr10:64,664,651-64,698,911 | chr10:66,424,408-66,458,668 | 34.3 | 13.0% | 0.00% | 20,657 (0.79) | **Denisovan** | 4,190 (3,317) | **2,406** (1,912) [core 1,090] | 4,278 (3,393) | 4,252 (3,379) | **5,466** | **17** / 0 / 6 | 39/39 / 39/39 | Carries D (1-2 copies) | **Reference: Africa-only Denisovan match** |
| **MUC7** | Positive control (Xu 2017) | chr4:70,463,199-70,494,212 | chr4:71,328,916-71,359,929 | 31.0 | 3.1% | 0.00% | 19,031 (1.08) | Neither (Altai 3,890) | **4,277** (4,636) | 4,492 (4,866) | 3,904 (4,229) | 3,890 (4,211) | 1,974 | 2 / 0 / **47** | 39/39 / 32/39 | Ordinary (9/1,628) | Deep ghost branch (neither archaic) |
| **KCNIP4** | Durvasula 2020 (Table 1) | chr4:21,027,288-21,059,216 | chr4:21,028,911-21,060,839 | 31.9 | 9.2% | 0.00% | 24,555 (1.30) | **Vindija Neand.** | 2,190 (2,852) | 2,159 (2,802) | **714** (923) | 1,470 (1,896) | 751 | 0 / **23** / 3 | 38/39 / 3/39 | Ordinary (9/1,281) | **Mirror of chr10 D (Neanderthal-leaning)** |
| **HSD17B2** | Durvasula 2020 (Table 1) | chr16:82,040,081-82,068,123 | chr16:82,073,686-82,101,728 | 28.0 | 8.9% | 0.10% | 22,396 (1.20) | Neither (Den 2,314) | 1,409 (1,691) | 2,314 (2,771) | 2,809 (3,366) | 2,696 (3,223) | 1,905 | 0 / 0 / **21** | 37/39 / 31/39 | Mixed/partial (60/476) | Moderate African branch (neither archaic) |
| **NF1** | Durvasula 2020 (Table 1) | chr17:31,310,290-31,328,200 | chr17:29,637,308-29,655,218 | 17.9 | 75.8% | 48.38% | 12,228 (0.64) | Neither (Altai 1,389) | 1,875 (1,206) | 1,869 (1,214) | 1,544 (1,003) | 1,389 (915) | 726 | 0 / 3 / 7 | 38/39 / 3/39 | Carries (1 copy, 114/218) | High-freq shared branch (neither archaic) |
| **MTFR2** | Durvasula 2020 (real Table 1 gene) | chr6:136,236,397-136,250,000 | chr6:136,557,535-136,571,138 | 13.6 | 2.8% | 0.03% | 8,416 (0.93) | Neither (Den 676) | 551 (513) | 676 (632) | 797 (745) | 959 (898) | 710 | 0 / 0 / 2 | 4/39 / 2/39 | Mixed/partial (13/245) | Shallow / ordinary |
| **MTBP*** | AI-suggested (**NOT** in Durvasula 2020) | chr8:120,500,917-120,537,437 | chr8:121,513,157-121,549,677 | 36.5 | 77.2% | 39.79% | 28,121 (0.90) | Neither (Altai 944) | 1,570 (1,408) | 2,046 (1,838) | 1,821 (1,635) | 944 (853) | 1,511 | 0 / 3 / 3 | 37/39 / 21/39 | Carries (2 copies, 184/187) | High-freq shared branch (not in paper) |
| **4qMB179** | Hammer 2011 (Table 1, 4q34.3) | chr4:178,447,793-178,460,000 | chr4:179,368,947-179,381,154 | 12.2 | 1.1% | 0.00% | 8,979 (1.34) | Neither (Altai 1,883) | 2,136 (2,866) | 1,938 (2,589) | 1,890 (2,527) | 1,883 (2,506) | 1,458 | 0 / 0 / **12** | 38/39 / 20/39 | Ordinary (1/321) | Deep ghost branch (neither archaic) |
| **chr11:127.7** | Stage Y2 non-archaic comparison | chr11:127,654,571-127,689,003 | chr11:127,524,466-127,558,898 | 34.4 | 9.1% | 0.00% | 27,194 (1.20) | Weakly Denisovan (1,456) | 1,755 (2,099) | 1,456 (1,735) | 1,603 (1,912) | 1,684 (2,002) | 1,842 | 9 / 1 / 16 | 37/39 / 31/39 | Mixed/partial (51/954) | Deep branch (weakly Den-leaning, not like chr10 D) |
| **HLA-A** | Immune-gene confounder control | chr6:29,946,523-29,965,378 | chr6:29,914,300-29,933,155 | 18.9 | 6.0% | 0.00% | 2,533 (1.30) | Neither (Altai 1,863) | **6,019** (7,794) | 5,341 (6,906) | 6,706 (8,676) | 1,863 (2,395) | 4,411 | 0 / 7 / 1 | 39/39 / 39/39 | Ordinary (23/3,433) | Immune-system balancing selection |
| **HLA-B** | Immune-gene confounder control | chr6:31,366,397-31,384,999 | chr6:31,334,174-31,352,776 | 18.6 | 3.9% | 0.03% | 12,253 (1.40) | Neither (all >10 Ma) | **8,787** (12,258) | 10,501 (14,637) | 10,670 (14,875) | 10,705 (14,910) | 6,438 | 0 / 0 / 2 | 39/39 / 39/39 | Ordinary (0/44) | Immune-system balancing selection |
| **APOL1** | African selection control | chr22:36,248,219-36,258,998 | chr22:36,644,265-36,655,044 | 10.8 | 2.3% | 0.00% | 921 (1.90) | All < 65 ka | 55 (105) | 33 (33) | 26 (26) | 61 (61) | 88 | 0 / 0 / 0 | 0/39 / 0/39 | Carries (1 copy, 46/131) | Recent selection (not archaic) |

## Open data sources & exact bytes downloaded
- **Modern phased genomes:** gnomAD HGDP+1KG v3.1.2 phased v2 BCFs (GRCh38; Koenig et al. 2024; Bergstrom et al. 2020; 1000 Genomes Project).
- **Archaic genomes:** Altai Denisovan, Vindija 33.19 Neanderthal, and Altai Neanderthal full snpAD VCFs (Pruefer et al. 2014, 2017, MPI-EVA, hg19), lifted with UCSC hg19->hg38 chain.
- **Ancestral ape alignments:** Ensembl REST 4-ape EPO alignments (homo_sapiens, pan_troglodytes, gorilla_gorilla, pongo_abelii).
- **Ancient African genome:** Ballito Bay A (ERR2126376, ENA PRJEB22660, Schlebusch et al. 2017 Science).
- **Literature verified:** Xu et al. 2017 (Mol. Biol. Evol., PMC5850612); Durvasula & Sankararaman 2020 (Sci. Adv., PMC7015685); Hammer et al. 2011 (PNAS, PMC3174671); Garrigan et al. 2005 (Genetics, PMC1449746).
- **Exact bytes downloaded (logged in stageZ8/bytes_Z8.log):** **91,499,191 bytes (91.50 MB)**. Scratch directory deleted after plotting.

## Artifacts
- Chart: [../figures/main/stageZ8_candidates.png](../figures/main/stageZ8_candidates.png)
- Results JSONs: /workspace/ghost-dna/followup/stageZ8/results/scan_summary.json, clock_summary.json, ballito_summary.json
- Scripts: /workspace/ghost-dna/followup/stageZ8/scan_candidates.py, clock_candidates.py, check_ballito.py, plot_Z8.py
