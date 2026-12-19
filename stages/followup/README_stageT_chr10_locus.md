# Stage T: close look at the chr10:66.4-66.6 Mb (hg19) cluster

Date: 17 Dec 2026 (12-ish PM ET). Status: DONE. Untested hypothesis framing throughout; "ghost group" means an unsampled lineage, not a species.
Code: `followup/stageT/` (fetch_T.py, fetch_T_san.py, prep_T.py, lib_T.py, analyze_T.py, analyze_T_other.py, analyze_T_other2.py, analyze_T_second_tract.py, plot_T.py). Results: `followup/stageT/results/*.json`. Plot: [../figures/main/stageT_chr10_locus.png](../figures/main/stageT_chr10_locus.png).

## Question
Stage S found that TRACE "DEN" labels in Yoruba are enriched at the Vindija-minus-Denisova driver windows, and that several of them sit at one place, chr10:66.44-66.56 Mb (hg19; about 64.66-64.73 Mb in hg38). What is going on there? Real structure, an ancestral-retention effect, or an artifact?

## Short answer
1. **It is real, strong haplotype structure, and Denisova sits on one side of it.** In a 34-kb tract (chr10:66,424,408-66,458,668 hg19) there is a class of haplotypes, call it **D**, that is:
   - found in **13% of African haplotypes in 1000 Genomes (171/1,322; Yoruba 10%, Luhya 24%)**, plus 12/694 haplotypes in admixed Americans, and in **0 of 2,992 European, East Asian and South Asian haplotypes**;
   - also present in HGDP San (3/12 haplotypes), Mbuti (5/24), Biaka (3/38), Mandenka (3/42) and Yoruba (6/42), so it is pan-African, not West-African-specific;
   - much more different from every other human haplotype than two ordinary humans are from each other (2.5-5 differences per kb vs about 0.7 per kb between ordinary haplotypes; naive clock several-fold older than a typical human pair, over 2 million years, an inflated, rough number);
   - nearly identical to the Altai Denisovan in the same tract (Denisovan is as close to D as D haplotypes are to each other: 2.2 vs 2.1 mismatches in the 66.44 Mb 10-kb window, vs 28 for the other haplotypes), while both Neanderthals sit with the other haplotypes (mismatches per 1,000 called sites over the 60-kb core: other haplotypes vs Altai/Vindija/Denisova 31.8/32.1/69.9; D 79.6/80.0/25.4).
2. **The Vindija-minus-Denisova excess here comes from this specific clade with Denisovan affinity.** It is neither a general retention of ancestral alleles nor a call-quality effect: at the 47 D-private derived sites the Denisovan carries the derived allele at 20/26 called sites (all homozygous), Altai and Vindija at 0/26; at the 43 sites where the other haplotypes carry the derived allele, both Neanderthals carry it at 27/28 and the Denisovan at 0/28.
3. **TRACE DEN calls track D, but catch only a small part of it.** All 10 Yoruba individuals with a DEN call in the cluster (5 in the first tract, 5 in the 66.49-66.64 Mb tracts) carry at least one Denisova-like haplotype (chance of this for the first 5 alone about 1 in 10,000, hypergeometric). But TRACE labels only 5 of 70 Yoruba/Luhya D haplotypes as DEN, and only 2 of the 22 Yoruba/Luhya TRACE-Ghost haplotypes are D. The Ghost labels here sit mostly on an ordinary lineage that is common in Europeans and South Asians.
4. **Artifact flags: mixed.** No sign of the usual call problems, but the tract is in a structural-variant-rich, repeat-rich desert, so a CNV or mapping artifact is not excluded (see below).

## Local TRACE calls (hg38 coordinates lifted to hg19 with the UCSC chain)
Population files: wafr = YRI (216 haplotypes), eafr = LWK (198). Tract-level picture at the cluster centre, 66.454 Mb:
- **YRI**: 6 haplotypes labelled DEN over hg19 66,423,757-66,483,756: NA18504.hap2, NA19095.hap2, NA19144.hap1 and hap2, NA19200.hap2, NA19257.hap1 (NA19144 is homozygous). 14 haplotypes labelled Ghost over about the same 66.417-66.488 Mb. Further DEN segments downstream: NA18912.hap2 (66,489,757-66,571,756), NA19118.hap2 and NA19210.hap2 (66,509,757-66,571,756), NA19131.hap2 and NA19184.hap2 (66,565,757-66,635,756).
- **LWK**: 8 Ghost (about 66.40-66.52 Mb), no DEN; NEA over 66,366,757-66,436,756 in 5 haplotypes.
- Other populations: EUR 12 and SAS 55 Ghost over the span, SAS 1 DEN; NEA in EAS (56) and Oceania (75) just upstream (hg19 about 66.37-66.44 Mb), i.e. an ordinary Neanderthal-introgressed segment in non-Africans.
- **Caution on phase:** TRACE hap1/hap2 order does not always match the phased 1000 Genomes VCF column order. In 3 of the 8 heterozygous DEN individuals checked across the three loci the Denisova-like haplotype is on the partner haplotype (NA19257 here; NA18489 at chr1:153.47; NA19238 at chr10:122.42). Haplotype-level work should use individuals, not hap1/hap2.

## What was streamed (free, public, indexed)
- 1000 Genomes phase 3 v5b, all 2,504 samples, phased, ancestral allele = INFO AA (Ensembl EPO): chr10:66.30-66.62 Mb (8,462 SNPs with AA), chr1:153.43-153.51, chr10:122.38-122.46.
- Altai Neanderthal, Vindija 33.19, Altai Denisovan: MPI-EVA snpAD VCFs (same mq25_mapab100 mask), same regions; archaics called at about 5,660 of 8,462 sites.
- HGDP San, Mbuti, Biaka, Mandenka, Yoruba (79 samples, 158 haplotypes): gnomAD HGDP+1KG phased v2, chr10:66.38-66.56 Mb (hg19; 4,272 sites; no chimp state, ancestral taken from 1000 Genomes AA at matching sites; sites monomorphic in the 79 samples are absent, so HGDP assignment uses the 47 D-private sites).
- **Downloaded: about 43.7 MB** (stageT/bytes_T.log: 42.8 MB data + header; plus about 0.9 MB UCSC REST lookups). Under the 50 MB target. No Ensembl calls.

## Analysis (core = 66,424,000-66,484,000 = the TRACE DEN span, 1,638 SNPs)
- Average-linkage clustering of all 5,008 1000G haplotypes on site differences (cut at 40 differences) gives 12 clusters of 8+ haplotypes covering 4,998 of 5,008; two clusters (cluster 1: 123 haplotypes, cluster 3: 60) have the archaic pattern "closer to Denisova than to Neanderthal by more than 2x"; together = D class (183 haplotypes).
- Distance to the archaic genomes: mean mismatch over human-polymorphic sites called in the archaic genome (genotype counted as allele fraction). Archaic-private variants are invisible, so counts are lower bounds and only compared between classes.
- 10-kb sliding track over 66.30-66.62 Mb: D vs other haplotypes. The D-versus-other difference sits in 66.424-66.459 Mb (D-private sites first/last: 66,424,408 and 66,458,668). Within D, the 10-kb windows have 1-3 differences between haplotypes; D vs other haplotypes 25, 17, 50, 29 per 10 kb at 66.42-66.46 Mb (other-vs-other 7-8).
- **Second and third DEN tracts (66.49-66.64 Mb):** the 5 other DEN-labelled haplotypes are also strongly Denisova-like over their own spans (22-32 mismatches per 1,000 sites to the Denisovan vs a population median of 50-74; ranks 0-1% for four; for NA19131 the partner haplotype is the Denisova-like one). These are different haplotypes from D (they do not share the D alleles), so the cluster has at least three adjacent Denisova-like tracts, not one.
- Rough clock (mu 1.25e-8 per bp per generation, 29 y; lower-bound counts): other haplotypes vs Altai/Vindija about 0.67-0.68 Ma (consistent with the known human-Neanderthal split), D vs Denisovan about 0.54 Ma, other haplotypes vs Denisovan about 1.5 Ma, D vs Neanderthals about 1.7 Ma, D vs other haplotypes about 2.8 Ma core-wide and several times larger in the most divergent 10-kb windows. Treat these as order-of-magnitude only.

## Artifact and context checks
- Call quality: median GQ/DP of the archaic genotypes at D-private sites vs other sites: Denisova 133/32.5 vs 128.5/32 (core 140/35), Vindija 119/30.5 vs 123/29.5, Altai 196/53.5 vs 191/51. No difference. Denisova het calls at D sites: 0 of 20. CpG share of the diagnostic sites: D 12.8%, other 14.0%, all 14.4% (no CpG-driven excess).
- Hardy-Weinberg of D among 504 W/E/C African individuals (Yoruba, Luhya, Esan, Mende, Gambian): D/D 14 observed vs 10.7 expected; D/other 119 vs 125.6. No heterozygote excess, which a simple paralogous-sequence artifact would give.
- UCSC hg19: CRG 100-mer mappability = 1.0 over the whole 34-kb tract (all unique); RepeatMasker covers 20.1 kb of 34.3 kb (59%; LINE 12.4 kb, SINE 3.3 kb, LTR 2.9 kb, DNA 0.9 kb); no genomicSuperDups hit in the tract (nearest: a 1.4-kb paralog of chr4 at 66.585 Mb, ANXA2P3 pseudogene, 90.7% identity). No blacklist or gap track entries.
- **Structural variation:** the tract is SV-dense. Notable calls overlapping it: a 1000 Genomes phase 3 copy-number "gain" chr10:66,401,574-66,458,411 (ends within 0.3 kb of the end of the D tract), 1000G deletions at 66,428,993-66,430,130 and 66,435,140-66,438,995, gnomAD-SV deletion 66,429,069-66,435,517, DGV losses 66,432,098-66,450,484 and 66,437,456-66,461,032. I could not test (without read depth or SV genotypes, not downloaded) whether D tags one of these. A structural-variant or mis-mapping origin of part of the D signal is therefore **not excluded**.
- Genes: no protein-coding gene within the tract or within about 1 Mb; nearest RefSeq entries ANXA2P3 (66.585 Mb, processed pseudogene), LINC02671 (66.66-66.68 Mb), LINC01515 (67.33-67.53 Mb). Recombination (deCODE, 1-Mb average) 0.52 cM/Mb, ordinary.
- UCSC phastCons call returned a JSON parse error once (not retried; not needed).

## The two other DEN driver windows
- **chr1:153.47 Mb:** 3 Yoruba DEN individuals. One (NA18489; DEN label on hap2, Denisova-like partner hap1: 25 per 1,000 to Denisovan) carries a Denisova-like haplotype. The other two do not (closest haplotype 65 and 71 per 1,000; Denisova-affine would be below about 40). A pan-African Denisova-like class exists at this locus (80 haplotypes, 77 African, 43 vs 75 mismatches to Denisova vs Neanderthals), but TRACE labels only a part of it.
- **chr10:122.42 Mb:** 2 DEN individuals (NA19238 YRI, partner haplotype at 15 per 1,000; NA19320 LWK, 34). Both carry a Denisova-like haplotype. A Denisova-like class of 101 + 36 haplotypes (African) exists; the 36-haplotype subclass has 6 Ghost labels and 1 DEN.
- Across all three loci, 8 of 10 DEN-labelled individuals (excluding the one ITU individual at the chr10 locus) carry a Denisova-like haplotype; the chr10:66.4-66.6 cluster is 10/10.

## Cluster-aware recount of the Stage S enrichment
Stage S counted 4 DEN driver windows out of 14 (28.6%) vs 5.9% non-driver. Two of those are 60 kb apart at chr10:66.44 and 66.50 Mb. Merging windows within 150 kb gives 13 driver loci with 3 DEN-positive (23%); non-driver DEN windows 8/136, 7 loci after merging nearby windows (about 6/129 excluding the 66.56 Mb window that belongs to the same locus). Fisher exact one-sided p about 0.04-0.05 (3/13 vs 6-7/129-130). The enrichment survives but is weaker once counted per locus, and it rests on three loci.

## What this does and does not say
- At this locus the "Denisovan-like" signal is a real, deep, African-specific haplotype class, not noise and not a ghost-group-versus-Neanderthal polarity effect. It shows up in San, Mbuti and Biaka as well, so it is pan-African.
- Alternative readings, all untested: (a) archaic gene flow from a Denisovan-related lineage into African ancestors after the out-of-Africa split; (b) a very old human lineage retained in Africa and lost elsewhere, with Denisova carrying a copy by gene flow in the other direction or from a shared source; (c) an old super-archaic source that contributed independently to Denisovans (Prüfer et al. 2014) and to Africans. D-versus-Denisovan similarity as close as within-D diversity (2.2 vs 2.1 per 10 kb) points to a recent shared copy rather than deep incomplete lineage sorting, but one Denisovan genome, one tract, and the SV flag mean this cannot be settled here.
- It does not show that TRACE's Ghost calls (the all-human line) are the same lineage as the Denisova-like class: at this locus they are mostly different haplotypes (only 2 of the 22 Yoruba/Luhya Ghost haplotypes are D).
- Effect on the "same line vs separate lines" picture: small. The top driver windows turn out to be locus-specific Denisova-like haplotype classes, which supports Stage Q2's reading that the Vindija-minus-Denisova excess is a few-locus effect and not a genome-wide separate Neanderthal-side line. At this one locus, DEN-labelled and Ghost-labelled haplotypes look like different lines, a mild lean towards separate at locus level. Overall odds for two separate lines stay about 1.5-2.5 out of 10 (roughly unchanged).

## Sources (all open)
- Zhang et al. 2026, TRACE, Science 393, doi:10.1126/science.aef8874 (corrected 11 Sep 2026); data Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0).
- 1000 Genomes Project Consortium 2015, Nature 526:68-74 (phase 3 v5b, ancestral allele from Ensembl EPO).
- Meyer et al. 2012, Science 338:222-226; Prüfer et al. 2014, Nature 505:43-49; Prüfer et al. 2017, Science 358:655-658 (snpAD VCFs, MPI-EVA, cdna.eva.mpg.de/neandertal/Vindija).
- Koenig et al. 2024 (gnomAD HGDP+1KG phased v2); Bergström et al. 2020, Science 367:eaay5012 (HGDP).
- Durvasula & Sankararaman 2020, Science Advances 6:eaax5097 (West African archaic test); Hammer et al. 2011, PNAS 108:15123 (archaic admixture in Africa).
- UCSC Genome Browser REST API (api.genome.ucsc.edu getData/track, hg19): rmsk (RepeatMasker), simpleRepeat (TRF), genomicSuperDups (Bailey et al. 2002), dgvMerged (MacDonald et al. 2014, DGV; includes 1000G phase 3 SVs and gnomAD-SV), wgEncodeCrgMapabilityAlign100mer (Derrien et al. 2012), recombRate (deCODE, Kong et al. 2002), ncbiRefSeqCurated (O'Leary et al. 2016); hg19ToHg38 liftOver chain.

## Limits
One tract and one Denisovan genome; naive molecular clock; 1000G phase 3 is low-coverage (about 7x) with statistical phasing; structural variation not resolved; HGDP D assignment based on 47 sites in 79 samples (San n=6 individuals); TRACE hap1/hap2 order mismatches the VCF phase for some individuals. Nothing was sent to Gemini; no paid calls.
