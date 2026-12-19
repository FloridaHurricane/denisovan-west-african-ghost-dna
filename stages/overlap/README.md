# Step zero: TRACE ghost segments vs Durvasula & Sankararaman (2020) — status 2026-12-16 (ET)
UNTESTED HYPOTHESIS ("subtract the all-human ghost segments, see what is left of the West African signal"). Nothing here is a finding.

## Sources (all cited)
- TRACE segment tables: Zhang, Biddanda, Johnson, O'Dushlaine, Moorjani 2026, Science 393, doi:10.1126/science.aef8874 (preprint doi:10.64898/2026.03.03.709416). Data: Zenodo "Trace_data", doi:10.5281/zenodo.19685110 (CC-BY-4.0), file trace_zenodo.tar.gz (1,761,202,686 B), md5 098206d1efcf48c446996398a34932be. Code: github.com/YulinZhang9806/trace_paper (MIT). Hominin bot confirmed the 11 Sep 2026 Science correction was cosmetic.
- Durvasula & Sankararaman 2020, Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097 (CC BY-NC 4.0). Data statement: local-ancestry calls at https://sriramlab.cass.idre.ucla.edu/public/ .

## What was done
1. Streamed the tarball (curl | python tarfile stream-mode), never storing it; read only data/tables/*.csv.gz and filtered each on the fly to chromosome,start,end,length,mean_posterior,assign_label,samplename,ID -> trace_filtered/*.tsv.gz (4.6 MB total). Small metadata (sample_info, hg38.chrom.sizes, SINGER exclude bed, READMEs) -> meta/ (<1 MB). Stream script: stream_filter.py. A first attempt matched only *.csv (tables are nested .csv.gz) and was killed after ~4 min; no data was lost or saved from it.
2. trace_sets.py / trace_null.py: per population, ghost-labelled segments -> 1 kb-bin haplotype counts (TRACE windows are 1 kb; all starts are multiples of 1000). Haplotype counts: EUR(GBR) 182, EAS(CHB) 206, SAS(ITU) 204, OCN(Oceania) 184, LWK 198, YRI 216 (the YRI haplotypes that sit inside the non-African ARGs as reference are not in the tables). Bins in the SINGER exclusion bed (masked+centromeres, 125 intervals) are dropped; callable autosome = 2,714,339,000 bp.
3. Set definitions (frequency f = fraction of that population's haplotypes with a Ghost segment over the bin):
   - shared_all6: f >= threshold in ALL six populations (EUR, EAS, SAS, OCN, LWK, YRI). Thresholds: any (>=1 haplotype), 2%, 5%, 10%.
   - yri_only_absent_outside_YRI_LWK: f_YRI >= threshold and 0 haplotypes in EUR/EAS/SAS/OCN (LWK allowed).
   - yri_only_absent_outside_YRI: same, and also 0 haplotypes in LWK.
   BED files of each set: results/bed_<set>_<threshold>.bed.gz (hg38, 1 kb resolution).
4. Null: circular shift of each population's track independently per chromosome, 100 shifts (keeps segment lengths/clustering).

## Results (autosomes only, hg38)
Per-haplotype ghost label counts: YRI 63,899 segments (5.05 Gb summed over 216 haplotypes, ~23 Mb/haplotype), LWK 45,599, EAS 36,895, EUR 31,232, SAS 28,700, OCN 14,091.
No chrX in any TRACE table (22 chromosomes only) -> an X comparison (hypothesis 3) is impossible from this release. D&S calls are also autosomal.

| set | threshold | segments | bp | % callable autosome |
|---|---|---|---|---|
| shared_all6 | any 1 hap | 507 | 24.82 Mb | 0.91 |
| shared_all6 | 2% | 129 | 5.33 Mb | 0.20 |
| shared_all6 | 5% | 41 | 1.65 Mb | 0.06 |
| shared_all6 | 10% | 17 | 0.55 Mb | 0.02 |
| yri_only (absent outside YRI+LWK) | any / 2% / 5% / 10% | 9515 / 3341 / 961 / 159 | 763.7 / 162.7 / 39.0 / 6.0 Mb | 28.1 / 6.0 / 1.44 / 0.22 |
| yri_only (absent outside YRI) | any / 2% / 5% / 10% | 8161 / 1778 / 366 / 40 | 416.8 / 56.5 / 10.8 / 1.4 Mb | 15.4 / 2.08 / 0.40 / 0.05 |
Per-chromosome table: results/trace_sets_per_chrom.csv. Summary: results/trace_sets_summary.csv. Ghost coverage by population: results/trace_ghost_coverage_by_pop.csv. Largest shared per-chromosome bp (2%): chr8 2.16 Mb, chr16 1.17 Mb, chr6 0.41 Mb; chr13/14/17/21/22 none.
- Shared set vs shift null: observed 24.8 / 5.3 / 1.6 Mb vs null mean 0.03 / 0.00 / 0 Mb (max 0.28 Mb at any-hap); empirical p = 0.0099 (the minimum for 100 shifts) at all thresholds. So the all-six overlap is far above chance, but it is a small part of the genome (the independence expectation is near zero, so ratios are meaningless and not reported).
- TRACE-internal "subtraction" preview (what share of each population's ghost sits inside shared_all6): YRI 8.1% of haplotype-bp (any-hap) / 3.3% (2%) / 1.5% (5%); LWK 9.7/4.2/2.1; EUR 18/6.8/3.0; EAS 21/7.2/3.0; SAS 18/7.3/3.3; OCN 30/11.7/5.1. At the 2% threshold 5.8% of YRI ghost segments touch a shared bin (>=1 bp) and 3.3% overlap it by >=50%. CSV: results/trace_shared_null_and_fractions.csv.
  => Under any of these shared-set definitions, subtracting TRACE's all-human ghost removes only ~1.5-8% of the YRI ghost bp. The remaining ~92%+ is still there for the D&S test. Caution: this uses TRACE's own YRI calls, not the D&S ArchIE segments, and TRACE recall is incomplete (preprint: ~50% with SINGER ARGs), so "not shared" partly means "not detected".

## D&S 2020 segment calls: NOT obtained
- sriramlab.cass.idre.ucla.edu: no response from the box on three attempts at different times, https and http (curl 000, direct fetch "could not resolve", WebFetch timed out). Stopped.
- Wayback Machine: CDX lists a single 200-status capture under /public/ (20200213030512, the 973-byte index page itself; no file captures were listed). Page fetches returned HTTP 429, later 503 "temporarily offline". Stopped; the archived index could not be read, so file names are unknown.
- Science Advances page: supplement = Sections S1-S9, Figs S1-S?, Tables S1-S8 (models/fits/ms commands); no segment files listed. Figshare and Zenodo searches found nothing. sriramlab/ArchIE on GitHub is code only.
- Overlap statistics (Jaccard, D&S-in-TRACE fractions, shuffles against D&S) were therefore NOT computed. No one was emailed.

## Disk
/workspace before the stream: 873 MB free (118G used). After: 15G free (used 105G; other agents changed the disk meanwhile, so the free-space gain is not ours). This project uses ~5 MB. Tarball never stored.
