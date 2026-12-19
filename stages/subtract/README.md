# Hypothesis 1, "subtract and see what's left", genome-wide proxy (16 Dec 2026, ET)
**UNTESTED HYPOTHESIS. This is a proxy based on overlapping segments. It is NOT a rerun of the Durvasula & Sankararaman (D&S) demographic test.**

## Sources
- D&S 2020: Durvasula A, Sankararaman S. Sci. Adv. 6:eaax5097, doi:10.1126/sciadv.aax5097 (CC BY-NC 4.0). Data: authors' ArchIE release, github.com/sriramlab/afr_archaic_maps -> Google Drive afr_archaic_maps_release.zip (sha256 d945eb21…2419). The data carries no explicit license. It has YRI and MSL only, 50 individuals each, and 50 kb windows. See ../ds2020/SEARCH_LOG.md.
- TRACE: Zhang, Biddanda, Johnson, O'Dushlaine, Moorjani 2026, Science 393:eaef8874, doi:10.1126/science.aef8874. Data: Zenodo doi:10.5281/zenodo.19685110 (CC-BY-4.0). The filtered tables and set BEDs are reused unchanged from ../overlap/ (definitions in ../overlap/README.md).
- Liftover: UCSC hg19ToHg38.over.chain.gz (and hg38ToHg19 for one gene check), via pyliftover 0.4.

## 1. D&S build = GRCh37/hg19 (confirmed)
- Per-haplotype files: on all 22 autosomes, the maximum window end lies between -94 kb and +32 kb of the **hg19** chromosome length. That fits 50 kb windows that end near the last SNP. Against **hg38** the differences run from -2.31 Mb to +2.77 Mb. Examples: chr9 is +2.77 Mb past the hg38 end, chr17 is 2.06 Mb short of it, and chr1 ends at 249,260,177, which is past hg38's 248,956,422.
- First windows start at 10176 (chr1) and 16050074 (chr22). These are the 1000G phase 3 hg19 first-SNP positions (chr22:16050075) minus 1.
- Correction to the earlier note: the freq-map's chr1 end (248,910,177) is below the hg38 length only because the freq map drops windows with strict-mask overlap under 0.7. The per-haplotype file runs to 249,260,177. The hg19 verdict stands.
- **Data quirk:** the released *freq map* sits one window (50 kb) to the right of the per-haplotype file. freqmap(s) best matches the recomputed strict freq at s-50 kb (genome-wide r=0.92 vs 0.16 at zero offset, with weaker matches on chr17 and chr19). The paper's Table 1 gene frequencies (NF1 0.83, HSD17B2 0.74, TRPS1 0.71, KCNIP4 0.73, MTFR2 0.67) match the freq map exactly. In the per-haplotype file, NF1 has no high-frequency window within ±1 window (max 0.17). Which file has the correct coordinates is unknown. The per-haplotype file is the main track here, and the freq map is a sensitivity track.

## 2. Liftover hg19 -> hg38 (55,932 windows, YRI∪MSL)
Each window was probed at its start, every 5 kb, and at its end. Results: ok 53,101; inverted but intact 143 (kept, flagged); internal gap with intact ends 26 (kept, flagged).
Dropped: 2,028 unmappable, 402 with an unmapped end, 136 split across chromosomes or strands, 41 non-monotone, 58 with length change >10%, and 13 mapped to another chromosome. That is **2,678 dropped (4.8%)**: 233 of the analysed (mask ≥ 0.7) YRI windows and 339 MSL windows. They hold 0.37% of the strict YRI signal. Kept: 53,254.

## 3. Agreement between methods (vs TRACE Yoruba; **TRACE has no MSL**, populations are YRI, LWK, GBR, CHB, ITU, Oceanians)
TRACE frequency = mean Yoruba ghost frequency (216 haplotypes) over the callable 1 kb bins of the lifted window. Windows need ≥50% callable bins. Null = 1000 circular shifts of the D&S track within each chromosome. p-values have a floor of 0.001.
| D&S track | n | Spearman (null mean ± sd) | top 1%: overlap / null mean (p) | top 5%: overlap / null mean (p) |
|---|---|---|---|---|
| YRI strict | 46,194 | 0.033 (0.003 ± 0.006), p≤0.001 | 5 / 4.9 (0.52) | 219 / 120 (≤0.001) |
| YRI P≥0.9 | 46,194 | 0.105 (0.004 ± 0.007), p≤0.001 | 6 / 4.8 (0.37) | 172 / 118 (≤0.001) |
| YRI freq map | 46,172 | 0.034 | 6 / 5.0 (0.39) | 187 / 120 (≤0.001) |
| MSL strict | 46,196 | 0.036 | 13 / 5.1 (0.009) | 212 / 121 (≤0.001) |
| MSL P≥0.9 | 46,196 | 0.093 | 8 / 4.8 (0.12) | 180 / 117 (≤0.001) |
| MSL freq map | 46,174 | 0.035 | 11 / 5.0 (0.035) | 187 / 120 (≤0.001) |
Top-k windows: k=462 at 1% and k=2,310 at 5%. Only about 5,150 YRI windows are non-zero at the strict cutoff. Ties were broken at random.
**Reading:** the agreement is real but very weak. It sits above the shift null, yet rho is only about 0.03–0.10. The very top windows of the two methods are almost entirely different for YRI. Windows where D&S reaches ≥40% mostly have TRACE frequency near 0 (see the hexbin).

## 4. Subtraction (signal = Σ freq × lifted bp, using the strict per-haplotype track; full table in subtraction.csv)
| TRACE shared_all6 threshold | genome share | YRI signal inside | YRI remaining | shift-null mean | obs/null | MSL inside | MSL remaining | MSL obs/null |
|---|---|---|---|---|---|---|---|---|
| any 1 hap | 0.99% | 0.86% | **99.1%** | 1.05% | 0.82 (p_depl 0.22) | 0.97% | 99.0% | 0.92 |
| 2% | 0.21% | 0.18% | **99.8%** | 0.24% | 0.76 (p_depl 0.36) | 0.20% | 99.8% | 0.85 |
| 5% | 0.06% | 0.08% | 99.9% | 0.08% | 0.97 | 0.06% | 99.9% | 0.83 |
| 10% | 0.02% | 0.02% | 100.0% | 0.02% | 0.64 | 0.02% | 100.0% | 0.63 |
- High-frequency windows: in YRI, 277 windows are ≥20% and 42 are ≥50%. Only 2 of the ≥20% windows touch the any-hap shared set, and none at 2% or above. None of the ≥50% windows touch it. In MSL, 284 windows are ≥20% (4 touch) and 48 are ≥50% (2 touch).
- The remainder's distribution is essentially identical to the original. For YRI at 2%: mean 0.00693 vs 0.00692, share ≥20% 0.602% vs 0.600%, max 0.85, KS D=0.0003, p=1.
- Enrichment vs chance: none. The P≥0.9 and freq-map tracks give the same picture (obs/null 0.7–1.3, all p ≥ 0.045, and only MSL P≥0.9 any-hap reaches p=0.045 for enrichment). D&S signal is **neither enriched nor depleted** in TRACE's shared set. It sits there at about the rate expected from area alone.
- Inside TRACE's **YRI-only** sets, D&S signal **is enriched**. For YRI-only absent outside YRI+LWK: 34.5% of signal in 29.8% of genome at any-hap (1.16×), 10.2% in 6.5% at 2% (1.57×), 3.5% in 1.6% at 5% (2.19×), 0.74% in 0.24% at 10% (2.86×), all p ≤ 0.003. MSL is similar (1.15–3.13×). The stricter "absent outside YRI incl. LWK" set is weaker: 1.03–1.62×, significant only at 5% (p=0.04 YRI, 0.02 MSL).

## 5. Limits (please read)
- This is a proxy. D&S's actual test fits demographic models to the **conditional site frequency spectrum (CSFS)**: the frequency spectrum in each West African sample of derived alleles that are also carried by an archaic genome. It is computed from 1000G genotypes and compared with msprime simulations. We have not rerun that. "99% remains" is about ArchIE-labelled windows, not about the CSFS-based 2–19% estimates.
- A real "subtract and refit" would mask the TRACE shared regions from the genotype data, recompute the CSFS, and refit the D&S models. It would need:
  - 1000G phase 3 hg19 VCFs for YRI/ESN/GWD/MSL. The full release is about 15 GB, but a sample subset streamed with bcftools/tabix would store about 1–3 GB.
  - The Altai Neanderthal and Denisovan high-coverage genotype calls (MPI-EVA). The full all-sites files run to hundreds of GB, but only 1000G variant positions are needed, so streaming by region is possible.
  - The human ancestral sequence (about 0.8 GB), the 1000G strict mask (about 0.1 GB), and the D&S model and simulation code, plus substantial CPU for simulations.
  - That is roughly a 2–3 week job. Nothing large was downloaded.
- The ArchIE release has 50 individuals per population and 50 kb windows. ESN and GWD are absent, and so is chrX.
- TRACE recall is incomplete (about 50% in the preprint), so "not shared" partly means "not detected".
- The two files in the D&S release disagree on coordinates by one window. The main conclusions are unchanged whichever track is used.
- Liftover dropped 4.8% of windows, which held 0.37% of the signal.

## Files
prep_windows.py (D&S per-window frequencies plus liftover) -> ds_windows_hg19_hg38.tsv.gz, prep_summary.json; analyze.py -> windows_with_trace.tsv.gz, agreement.csv, subtraction.csv, results.json; plots.py -> ds_vs_trace_hexbin.png, subtraction_bars.png. Seed 20261216, 1000 shifts. Scratch files (venv, chain files) were deleted.
