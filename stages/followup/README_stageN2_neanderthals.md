# Stage N2: Chagyrskaya 8 and Mezmaiskaya 1 at the Africa-private windows (UNTESTED HYPOTHESIS) - BLOCKED, NOT RUN

Attempted 17 Dec 2026, about 05:00 ET. **No genome could be added with byte-clipped fetches, so no new polarity result exists for this stage.** Nothing was worked around. A "ghost group" means an unsampled lineage.

## What was tried
- **Chagyrskaya 8** (28x genome; snpAD genotypes, hg19; MPI-EVA `/neandertal/Chagyrskaya/VCF/chr*.noRB.vcf.gz` with `.tbi` files). The README says "All data is made freely available", asks users to observe the Ft. Lauderdale principles, and states the files were generated with snpAD restricted to mappable regions with MQ ≥ 25 (https://cdna.eva.mpg.de/neandertal/Chagyrskaya/VCF/README and .../Chagyrskaya/README).
  - The data are open, but the files are **plain gzip, not block-gzip (BGZF)**. I checked the first bytes of chr1 and chr21: the gzip flag byte is 08 (file name only) with no BGZF extra field, whereas the Altai, Vindija and Denisova files carry it. The `.tbi` linear index is all zeros.
  - The fetcher failed with the same error ("bad bgzf magic") on the first two windows in each of the two jobs (San+Mbuti and Yoruba). Following the stop rule, I stopped after that and made no further attempts.
  - A plain gzip stream cannot be range-read. The only ways in would be to download or stream whole chromosome files (about 0.55–0.6 GB each; the full set is about 14 GB), or to re-compress them. Both break the 0.4 GB hard stop and are workarounds, so I did not do either.
- **Mezmaiskaya 1.** The MPI-EVA folder holds only BAM alignments (`Pruefer_etal_2014_bam`, `Pruefer_etal_2017_bam`); there is no VCF. Genotyping from BAMs would be a different pipeline and is not a byte-clipped fetch, so I skipped it. Mezmaiskaya 2 is also BAM-only.
- `ChagyrskayaOkladnikov/VCF` has only pseudohaploid capture-site files (Skov et al. 2022), which cannot give the same statistic.

## Bytes
About **0.021 GB** (San+Mbuti 0.017 GB: chains, metadata, indexes; Yoruba 0.003 GB). Workers 3 for about 1 minute. Paid or AI Studio calls: 0. Scratch deleted.

## What it means
Stage N's answer (Neanderthal-wide excess, +0.23 to +0.27 Altai−Denisova) is unchanged and untested against a third Neanderthal lineage. Stage O instead tests by simulation whether a Denisovan-only effect can produce it.

## Sources
- Mafessoni F et al. 2020. PNAS 117:15132 (Chagyrskaya 8).
- Prüfer K et al. 2014. Nature 505:43 and Prüfer K et al. 2017. Science 358:655 (Mezmaiskaya 1 alignments and snpAD).
- Hajdinjak M et al. 2018. Nature 555:652 (Mezmaiskaya 1 and 2; details not re-read).
- Skov L et al. 2022. Nature 610:519 (Chagyrskaya/Okladnikov capture data; details not re-read).
- MPI-EVA README files linked above.
