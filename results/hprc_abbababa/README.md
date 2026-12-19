# Long-read SV/inversion check, chr13 unbroken length, ABBA-BABA sharing tests

Untested hypothesis work, open data only. All 34 Denisovan-looking stretches are called "Denisovan-looking", never "Denisovan DNA".

## Re-run order (Python: /workspace/ghost-dna/catalog/followup/.venv/bin/python)
1. liftover_check.py -> liftover_check_34.tsv (hg19 -> hg38; 34/34 match; chr13 hg19 105,866,000 -> hg38 105,213,649; Block D hg19 66,424,408-66,458,668 -> hg38 64,664,651-64,698,911)
2. task1_hprc_sv.py, then task1_summarize.py -> task1_longread_sv_inversions_34_clean.tsv
3. fetch_ballito_flanks.py -> scratch/ballito_flank_*.npz (kept, ~96 KB, avoids re-streaming Ballito reads)
4. task2_tract_lengths.py -> per-SNP marker and window tables. NOTE: task2_refine.py also needs the cached arrays scratch_chr13_105866000.npz and scratch_chr10_66426000.npz, which were deleted to save disk. They are rebuilt from local files by the loader in task2_tract_lengths.py (function load()).
5. task2_refine.py -> task2_tract_lengths_refined.json (deCODE divisor fixed to 1e6). "inclusive" counts Ballito "mixed" reads as compatible; "strict_ballito" does not.
6. task3_abbababa.py -> task3_abbababa_sets.tsv, task3_abbababa_per_locus.tsv
7. make_summary.py -> summary_hprc_chr13_abbababa.json ; plot_summary.py -> hprc_chr13_abbababa_summary.png

Expected age uses E[L] = 1/(r t) with 29 years per generation. The chance a tract is at least the observed length assumes exponential decay.

## Sources
- HGSVC3 release 1.0 GRCh38 SV and inversion calls: https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/release/Variant_Calls/1.0/GRCh38/
- HPRC Release 2 Minigraph-Cactus v2.1: https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/v2.1/hprc-v2.1-mc-grch38/ (AWS Open Data)
- deCODE 2019 recombination map (Halldorsson et al. 2019, Science)
- pyrho population recombination maps (Spence & Song 2019), YRI
- gnomAD HGDP + 1000 Genomes haplotypes (local cache)
- Archaic genomes: Altai Denisovan, Vindija, Altai and Chagyrskaya Neanderthals (MPI-EVA)
- Ballito Bay A: Schlebusch et al. 2017, ENA run ERR2126376
- UCSC hg19ToHg38 chain
