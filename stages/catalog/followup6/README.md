# Follow-up 6: dense real African baseline (chr19-22) and pipeline audit (18 Dec 2026). Untested hypothesis

**Status: untested hypothesis work, not yet peer-reviewed or independently confirmed.**

Earlier simulations of the structured-ancestry models made far more moderately old ("deep") stretches per genome than our real catalog holds (about 4,000-6,500 vs 203 verified or 312 Tier-1). This step asks whether that gap is real or comes from how the real catalog was counted, and whether stitching (phasing) errors could create block-D-level stretches.

## Real baseline

- Dense scan of real 1000 Genomes Phase 3 African genomes on chr19-22 (hg19): 34-kb windows every 17 kb, **13,028 grid windows** over 221.6 Mb, streamed once per chromosome.
- With the archaic+strict mask and the simulations' 5-30% block rule, **4,145 windows** were clean enough to score. Their block-vs-ordinary difference (per 10 kb): median **15.14**, 99th percentile **35.91**.
- Real clean windows reach block D's level: 1.47% of scored masked windows are at or above 34.15.
- The earlier 9-20x gap mostly came from a **filter mismatch**: the Tier-1 candidate screen used for our real catalog keeps only about **2.1%** of real deep windows (24 of 1,121 masked deep windows on chr19-22), while the simulations counted all deep windows. Counted the same way, the real dense scan and the simulations are much closer.

## Pipeline audit

- **Mutation-rate / density scaling:** the simulated medians already match the real median closely (sim/real median ratio 0.96-1.00 for the merger and Cousins models), so a global downward scaling is not needed to line the models up.
- **Stitching (phase-switch) errors** were added to simulated African pairs in the Ragsdale 2023 merger model (pyrho YRI map, 40 replicates). They only **lower** scores: block-D-level stretches per genome fell from 50.6 (no errors) to 23.3 (0.5% switch rate) and to 0 at 1% or more; deep stretches fell from 4,039 to 3,228 (0.5%) and 2,710 (1%). So stitching errors cannot create the block-D-level stretches seen in real data.

## DNA-copying (gene conversion) sensitivity runs: still running

Three runs on the pyrho YRI map are **currently running** and are not in this commit:
1. Cousins et al. 2025 structured model (split 1.5 Ma, merge 290 ka, 80/20) with full gene conversion (5.9e-8 per bp).
2. Ragsdale 2023 merger with half gene conversion (3.0e-8).
3. Ragsdale 2023 merger with quarter gene conversion (1.5e-8).

Scripts: `rescore_gc.py`, `summarize_gc.py`, `run_all.sh`. `results/gc_sensitivity_summary.json` holds the earlier (part 6) gene-conversion comparison and will be updated when these runs finish.

## Sources (open data)

- 1000 Genomes Project Phase 3 v5b genotypes (hg19), https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ (1000 Genomes Project Consortium 2015, *Nature* 526:68).
- Archaic callable masks: Altai Denisova and Vindija 33.19 FilterBed masks, MPI-EVA, https://cdna.eva.mpg.de/neandertal/Vindija/VCF/.
- Models: Ragsdale AP et al. 2023, *Nature* 617:755; Cousins T, Scally A, Durbin R 2025, *Nature Genetics* 57:856.
- Maps: pyrho YRI (Spence & Song 2019, *Science Advances* 5:eaaw9206); deCODE 2019 (Halldorsson et al. 2019, *Science* 363:eaau1043).
- About 1.09 GB streamed for the dense baseline.

## Files

- `baseline/scan_dense_real.py`: dense real scan; writes `baseline/results/dense_real_chr{19,20,21,22}.json`.
- `baseline/summarize_baseline.py`: `baseline/results/baseline_partial.json`.
- `baseline/audit_scaling.py`: `baseline/results/audit_scaling.json`.
- `baseline/phase_switch_sim.py`, `phase_switch_sim_low.py`, `analyze_phase.py`, `analyze_phase_high.py`: stitching-error test; summaries `phase_switch_summary.json` (0-1.5%) and `phase_switch_summary_high.json` (5%, 10%). The large per-replicate files are not stored here.
- `baseline/build_final.py`: merges the baseline and audit.
- `baseline/results/baseline_audit_summary.png`: summary chart.
