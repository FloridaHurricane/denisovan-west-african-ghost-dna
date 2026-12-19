# Body-trait links and the "two waves" length test across the 34 Denisovan-looking stretches

Untested hypothesis work, open data only. Scripts (Python: /workspace/ghost-dna/catalog/followup/.venv/bin/python):
1. partA_diag_snps.py -> diagnostic_deep_snps_34.tsv
2. partA_vep.py -> vep_diagnostic_snps.json ; partA_consequences.py -> diagnostic_deep_snps_34_annotated.tsv
3. partA_gwas_ld.py -> gwas_ld_check_34.tsv (needs the GWAS Catalog bulk file; re-download from https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations-full.zip)
4. partA_gtex_byvariant.py -> GTEx eQTL/sQTL at diagnostic SNPs ; partA_gtex_diag_table.py -> gtex_diagnostic_snp_qtls.tsv
5. partA_gtex_analyze.py -> gtex_qtl_ld_check_34.tsv (location scan, 20/34 stretches)
6. build_traits_table.py -> traits_functional_34.tsv
7. partB_two_waves.py -> two_waves_lengths_34.tsv ; partB_stats.py -> two_waves_stats.json
8. make_summary.py -> summary_traits_and_two_waves.json, traits_and_two_waves_summary.png

Sources: Ensembl VEP REST (GRCh37/GRCh38); NHGRI-EBI GWAS Catalog (release 2026-12-08); GTEx Portal API v2 (GTEx v8);
gnomAD HGDP+1kGP haplotypes (local); deCODE 2019 map (Halldorsson et al. 2019); pyrho YRI map (Spence & Song 2019).
