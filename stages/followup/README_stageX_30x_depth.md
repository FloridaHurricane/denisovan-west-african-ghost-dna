# Stage X: 30x NYGC read-level check of chr10 haplotype D (UNTESTED-HYPOTHESIS WORK)

Question: is haplotype D (hg19 chr10:66,424,408-66,458,668 = hg38 chr10:64,664,651-64,698,911; near-identical to the Altai Denisovan, in 13% of African haplotypes, 0 non-African; Stages T/V) a clean diploid haplotype, or a copy-number / mapping artifact? Done in free local Python. Say "ghost group", not "species"; all readings are untested hypotheses.

## Sources (open data)
- 1000 Genomes high-coverage GRCh38 (NYGC 30x, ~36x) CRAMs, ENA study ERP114329, https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ (Byrska-Bishop et al. 2022, Cell 185:3426, doi:10.1016/j.cell.2022.08.004; 1000 Genomes data are openly released, Fort Lauderdale / no-restriction terms).
- NYGC 30x phased SNV/INDEL/SV panel and the Illumina ensemble SV callset (same project, 3,202 samples), tabix-sliced by HTTP range.
- hg38 reference window: UCSC (Kent et al. 2002), chr10:64.48-64.88 Mb, N-padded to chr10 length. hg19-to-hg38 lift: UCSC liftOver chain.
- pysam / htslib (Li et al. 2009, doi:10.1093/bioinformatics/btp352) to read sparse CRAM slices fetched by byte range (only the containers covering the tract +-100 kb).

## Plan C: 30x SV genotypes (code fetch_C.py, analyze_C.py; results/stageX_30x_sv.json)
- Queried chr10:64,564,651-64,798,911 (tract +-100 kb): 39 SV records, 19 with >=5 carriers. Genotype r2 vs number of D copies, AFR: max 0.0357 (312-bp deletion at hg38 64,660,374, outside the tract). In-tract SVs: DEL 64,669,238 r2 0.0003 (6 carriers), DEL 64,675,388 r2 0.0019 (16), DEL 64,682,058 r2 0.0046 (42). The two in-tract DUPs have 1 carrier each and 0 D copies.
- Other two DEN loci: chr10:122.42 Mb (hg38 ~120.66): one deletion, 4 carriers, none with D-class haplotype; chr1:153.47: one deletion, 1 carrier, 0 D copies.
- Result: no 30x SV (deletion, duplication or insertion) tags D, same as the Stage V phase-3 SV result.

## Plan A: raw 30x depth and alignment quality (code depth_A.py, analyze_A.py, mismatch_check.py, plot_X.py)
Samples: 8 homozygous-D carriers (NA18504, NA19144, NA19324, NA19328, NA19360, NA19378, NA19394, NA19443) vs 9 matched non-carriers (NA18923, NA18924, NA19098, NA19117, NA19385, NA19397, NA19436, NA19462, NA19471), YRI and LWK. Planned 10 + 10; three were unavailable (see Problems). Depth ~30-41x per sample.
Normalised to each sample's own flank (>=10 kb outside the tract, 181 1-kb bins); tract = 34 1-kb bins fully inside.

| Metric (tract) | homozygous D | non-carrier | p (MW) |
|---|---|---|---|
| tract/flank depth ratio | 0.996 +- 0.018 (0.975-1.024) | 1.000 +- 0.027 (0.947-1.029) | 0.48 |
| mean tract depth (x) | 31.7 | 31.9 | |
| MAPQ-0 depth (x) | 0.0034 | 0.0023 | |
| mean MAPQ | 59.94 | 59.94 | 0.61 |
| MAPQ 0 reads | 0.04% | 0.03% | 0.09 |
| soft-clipped reads | 1.69% | 1.28% | 0.004 |
| discordant pairs | 0.67% | 0.65% | 0.54 |
| mate on other chromosome | 0.62% | 0.54% | 0.14 |
| split (SA) reads | 0.07% | 0.08% | 0.96 |
| mismatches per aligned base | 0.64% | 0.34% | <0.001 |
| D-specific allele fraction, 83 sites, MAPQ>=20 | 0.9999 (min sample 0.9996; no site <0.96) | 0.0001 | |
| depth at the 83 D sites / flank | 0.98 | 0.99 | 0.82 |

- Depth profile: no 1-kb bin differs between groups by |t|>3 (max |t| 2.71 of 235 bins); the largest group difference inside the tract is 0.10x. Two dips/spikes in the window (64.638-64.640 Mb about 0.6-0.7x, 64.7037 Mb 1.3x) are outside the tract and identical in both groups.
- Allele balance: all 664 homD site observations are 96.7-100% D-allele; none sits at 0.5 or 0.67 (what a collapsed duplication would give). Calibration: 305 het SNV observations in the same samples give 0.507 mean alt fraction, 96% within 0.3-0.7.
- The homD mismatch excess (0.64% vs 0.34%) and the modest extra soft-clipping (1.7% vs 1.3%) match the divergence of D from the GRCh38 reference: expected SNV alt-allele rate from panel genotypes (756 SNVs in the tract) is 0.35% (homD) vs 0.10% (noD); observed vs expected across samples r = 0.98 (mismatch_check.py). The remaining ~0.05 percentage-point extra is small (indels / multi-base divergence).

## Verdict (untested hypothesis, mainstream reading)
D behaves like a clean diploid, uniquely mapped 1.0x haplotype in 30x data: no copy-number change, no MAPQ-0 pile-up, no excess discordant / split / other-chromosome mates, and ~100% D allele in homozygous carriers. It does not look like a duplication, deletion or paralog-mismapping artifact. It is a divergent haplotype that reads align to with extra mismatches, which is what an archaic-like segment predicts. Limits: 8 vs 9 samples; one pair of populations; tract +-100 kb only; this does not prove archaic origin (a deep-coalescence or balancing-selection haplotype is still possible; Stage T/W context).

## Problems and honest accounting
- NA19467 (homD): ENA .crai URL returns an HTML directory page (no usable index). NA19200 (homD): the ENA .cram URL answers with a 4,096-byte stub (Content-Length 4096), so it cannot be sliced; an earlier "success" for NA19200 had 0 reads and was removed. NA18908 (noD): the same curl OpenSSL SSL_read EOF error occurred twice on the CRAM range request, so per the rule it was not retried a third time. No substitute homD samples exist in YRI/LWK (all 10 were planned); the 1000G mirror path guessed for NA19144/NA19200 returned 404 and was not pursued.
- Plan C cost ~9 MB (vs 1-3.5 MB planned) because of bigger tbi/slice sizes.

## Download accounting
Total streamed: 65.67 MB (bytes_X.log; pysam wheel 3.97 MB, 17 crai indexes, CRAM header/slice containers, reference window, panel/ensemble slices, ped, chain). Under the 65-80 MB target. Scratch (sparse CRAMs, venv, ref, VCF slices) deleted; compact results kept (results/*.json, per_sample/*.npz, *_ab.json). Plot: [../figures/main/stageX_30x_depth.png](../figures/main/stageX_30x_depth.png).
