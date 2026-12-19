# Ghost segments vs testis-enriched genes — first pass (UNTESTED HYPOTHESIS), 2026-12-16 (ET)

**Hypothesis (untested, exploratory):** archaic "ghost" segments are depleted around testis-enriched (sperm-related) genes, and the depletion differs between ghost segments shared across all TRACE populations and those seen only in West Africans (YRI). Nothing here is a finding. Framing: the ghost-introgression picture itself is debated (see ../references.md); TRACE's calls are a lower bound (~50% recall), and "not shared" partly means "not detected".

**Autosomes only.** TRACE tables contain no chrX, and the Durvasula & Sankararaman (2020) calls are also autosomal (and not obtained), so the X-chromosome part was skipped.

## Sources
- Ghost segments: Zhang, Biddanda, Johnson, O'Dushlaine, Moorjani 2026, Science 393:eaef8874, doi:10.1126/science.aef8874; data Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0). Segment sets built in ../overlap/ (hg38, 1 kb bins, SINGER exclusion mask).
- Genes: Human Protein Atlas **v26.0** (Ensembl 109, GRCh38), https://www.proteinatlas.org/download/proteinatlas.tsv.zip (licence CC BY 4.0, https://www.proteinatlas.org/about/licence; file dated 2026-11-10, zip md5 2f76a5a567cff6971f58ea5d6b0f9980, 7.2 MB). Citation: Uhlén et al. 2015 Science 347:1260419 and the HPA website. Testis-enriched = "RNA tissue specificity" = "Tissue enriched" with testis as the enriched tissue (>=4-fold higher mRNA in testis than any other tissue). Gene coordinates come from the same file (no separate GENCODE download needed). The 45 MB TSV was deleted after use; re-download from the URL above to rerun (script expects it at scratch/proteinatlas.tsv).

## Gene sets (autosomes)
- HPA protein-coding genes on chr1-22: 19,226; eligible (>=50% of the gene +-50 kb window callable): **19,224**.
- **Testis-enriched: 775** (932 genome-wide incl. 131 chrX, 23 chrY, 3 unmapped; those excluded).
- **Control (all)**: the other 18,449 protein-coding genes (non-testis-enriched).
- **Matched control**: 3,875 genes (5 nearest per testis gene, no replacement) matched on log10 gene length, local gene density (protein-coding genes within +-500 kb of gene midpoint) and callable fraction. Balance: median length 15.8 kb vs 15.7 kb (control_all 27.0 kb); density 16.55 vs 16.61 (all 17.35). GC / recombination were NOT matched (needs hg38 sequence / a recombination map; skipped to stay within the download budget). results/gene_groups_balance.csv.

## Methods
1. Segment sets (callable-masked 1 kb bins): shared by all six TRACE populations at >=2% and >=5% haplotype frequency; YRI-only (>=2% / >=5% in YRI and absent from EUR/EAS/SAS/OCN, with LWK either allowed or also required absent); baselines: all YRI ghost bins (>=1 haplotype, 43.7% of callable genome) and YRI >=2% (12.0%).
2. Per gene window (gene body, and body +-50 kb): (a) mean fraction of callable window covered by the set; (b) fraction of genes with any overlap. Ratio = testis mean / control mean. "Raw" ratio is plain; "smoothed" ratio adds half a gene to each numerator (needed so zero counts don't give 0/0; **at tiny sets the smoothing dominates, so use raw ratios and treat them as uninformative**).
3. Null: circular shift of the segment track within each chromosome, independently per chromosome and per set, **2,000 shifts**, track re-masked by the callable mask after shifting (keeps segment lengths and clustering, breaks position relative to genes). p = (1+#null as/more extreme)/(2001); two-sided = 2x smaller tail. Primary comparison is testis vs matched control (smoothed log-ratio statistic); control_all is secondary.
4. Shared vs YRI-only: difference of log ratios (testis/matched). Two tests: (i) shift-null of the difference (independent shifts per set, 2,000); (ii) segment-level label permutation (pool shared + YRI-only segments, randomly relabel, 10,000 permutations; cover metric only).
5. Scripts: testis_analysis.py (run: python3 testis_analysis.py 2000), postprocess.py (adds raw ratios). ~5 min on the box.

## Results (autosomes, +-50 kb window; matched control; 2,000 shifts)
Raw ratio = testis/matched. "Null 95%" = middle 95% of shift-null ratios (smoothed). p two-sided; (depletion one-sided p).

| set | genome % | cover ratio (null 95%) | p (depl.) | overlap ratio | p (depl.) |
|---|---|---|---|---|---|
| shared all-6, >=2% | 0.20 | 1.05 (0.37–3.7) | 0.68 (0.66) | 2.27 (5 testis genes touched vs ~2.2 expected from matched rate) | 0.078 (0.96) |
| shared all-6, >=5% | 0.06 | 0 (0 testis genes touched; null 0.5–6.7) | 0.67 (0.67) | 0 | 0.70 (0.73) |
| YRI-only (not outside YRI+LWK), >=2% | 5.99 | 1.15 (0.78–1.23) | 0.14 (0.93) | 1.00 (0.83–1.17) | 0.84 (0.58) |
| same, >=5% | 1.44 | 0.80 (0.61–1.54) | 0.49 (0.25) | 0.88 (0.70–1.38) | 0.54 (0.27) |
| YRI-only (not outside YRI), >=2% | 2.08 | 1.06 (0.68–1.39) | 0.61 (0.69) | 0.98 (0.76–1.24) | 1.00 (0.50) |
| same, >=5% | 0.40 | 0.78 (0.48–2.1) | 0.71 (0.36) | 0.76 (0.52–1.7) | 0.43 (0.21) |
| all YRI ghost, >=1 haplotype (baseline) | 43.7 | 1.04 (0.91–1.07) | 0.16 (0.92) | 1.01 (0.93–1.05) | 0.50 (0.75) |
| all YRI ghost, >=2% (baseline) | 12.0 | **1.21 (0.82–1.17)** | **0.018** (0.99) | 1.06 (0.85–1.13) | 0.28 (0.86) |

Gene-body-only windows (flank 0) give the same picture (smallest depletion p = 0.23). Full tables incl. control_all comparisons: results/enrichment_by_set.csv. Testis genes touched in +-50 kb: shared 2% = 5 of 775; YRI-only (LWK allowed) 2% = 113; all-YRI any = 470 (results/power_context.csv).

**No set shows depletion.** The smallest depletion p-value in any of the ~64 tests is 0.21; the lowest p overall (all-YRI >=2%, cover metric, p=0.018) points to slight **enrichment** (ratio 1.2) and does not survive correction for the ~64 tests run (and isn't reproduced at the >=1-haplotype baseline or in the overlap metric). With control_all, shared-2% overlap ratio 2.05 (p=0.031) is likewise nominal, rests on 5 genes, and is not corrected.

### Shared vs YRI-only (direct)
Ratio of ratios (shared / YRI-only, testis/matched, +-50 kb, cover metric): vs YRI-only-LWK-allowed 2%: raw ratios 1.05 (shared) vs 1.15 (YRI-only); smoothed ratio-of-ratios 1.24 (shift-null p=0.73; label-permutation p=0.73); vs YRI-only strict 2%: 1.33 (p=0.64 / 0.65); 5% comparisons: 2.5–2.7 but driven by the smoothing on zero counts (p 0.27–0.36 shift / 0.36–0.43 permutation). Overlap-metric differences: p 0.12–0.52 (shift). **No detectable difference** between shared and YRI-only. Table: results/shared_vs_yri_only.csv.

## Power and caveats (read before interpreting)
- **Shared set is tiny**: 129 segments / 5.3 Mb at 2% (0.20% of the callable genome), 41 segments / 1.65 Mb at 5%. Only 5 testis genes (of 775) lie within 50 kb of a shared segment at 2%, and 0 at 5%. The shift-null middle 95% for the shared-2% ratio is 0.37–3.7 (SD of log-ratio ~0.58): only an effect of roughly 3-fold or more would be detectable, so a real depletion of any realistic size could not be seen. The 5% shared set has essentially no power. Shared segments also sit mostly on chr8/chr16.
- YRI-only sets have much better power (null SD of log-ratio 0.09–0.18 for 2% sets, i.e. ~±20–35% effects detectable at 95%; 0.2–0.4 for 5% sets) and show no depletion.
- TRACE recall is ~50% (preprint), so the "shared" and "YRI-only" labels mix real sharing with non-detection; YRI-only is also confounded by YRI/LWK sampling (216/198 haplotypes vs 182–206 elsewhere; absent-in-others requires 0 haplotypes in 4 populations).
- Segment filters (>50 kb, >=0.05 cM, posterior threshold of the TRACE tables) bias toward longer segments; gene-dense/low-recombination regions and background selection affect both detection and archaic retention. Matching handles length and local gene density only; GC and recombination are unmatched. The circular-shift null also does not remove these genomic correlations (it tests against random placement), which is why the matched control is the primary comparison.
- Testis-enriched genes are shorter on average and cluster (e.g. chr19, chr17 gene-dense regions); clustering reduces the effective number of independent genes (the shift null accounts for this partly, a gene-level bootstrap was not done).
- HPA categories are based on bulk RNA; "group enriched" testis genes (with another tissue) were not included. The existing literature on archaic ancestry deserts and gene function (e.g. Sankararaman et al. 2014 Nature 507:354 and Petr et al. 2019 PNAS, reporting Neanderthal ancestry depleted in testis-expressed genes and on chrX; cited from memory, not re-checked this session) concerns Neanderthal ancestry in non-Africans; its relevance to ghost segments is exactly what is untested here.
- ~64 tests run, no multiple-testing correction; treat nominal p<0.05 as exploratory.
- The D&S 2020 ArchIE calls were not available, so this uses TRACE's YRI calls only.

## Takeaway
In this first pass, TRACE ghost segments are **not depleted** around testis-enriched genes in any set (ratios ~0.8–1.2, p>0.2), and shared vs YRI-only show no detectable difference, but the shared set is too small (about 5 Mb) for the test to say much about it.

## Files
testis_analysis.py, postprocess.py, results/{enrichment_by_set.csv, shared_vs_yri_only.csv, power_context.csv, gene_groups_balance.csv, genes_used.csv.gz (all 19,224 eligible genes with coordinates, testis and matched flags), run_meta.json}. Disk used: ~0.9 MB kept; scratch (HPA download ~52 MB) deleted.
