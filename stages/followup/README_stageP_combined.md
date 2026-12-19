# Stage P: combined model, ghost-group input to the Denisovan + human→Neanderthal flow, with a TRACE-like caller (msprime; UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 05:25–06:25 ET, on the shared box. Simulations only: **0 GB downloaded**. No paid or AI Studio calls, no cloud agents. A "ghost group" means an unsampled lineage, not a named species.

## Question
The real data show the Neanderthal-minus-Denisovan excess in polarity A in Africa-private windows but not in TRACE-shared windows (San+Mbuti):

| Window set | Vindija − Denisova dA |
|---|---|
| Africa-private | +0.25 [+0.05, +0.44] (stage L2) |
| Africa-private, Altai Neanderthal − Denisova | +0.23 [+0.04, +0.43] (stage N) |
| TRACE shared_all6 | −0.03 [−0.17, +0.11] (stage L2) |
| Yoruba TRACE (stage K) | −0.11 [−0.22, −0.01] |

Stage M tested a Neanderthal-only effect and stage O a Denisovan-only effect; neither worked at realistic sizes. Stage P asks whether the two together, at realistic sizes, fit both targets at once.

## Design (stageP/sim_P.py, analyze_P.py, plot_P.py)
- **Baselines:**
  - **COUS:** Cousins-like deep structure. The ghost group splits 1.5 Ma and contributes 20% to all modern humans at 300 ka.
  - **COUS5:** the same, with 5% admixture. Added because COUS makes far more TRACE-like calls than TRACE does.
  - **A1:** Ragsdale et al. 2023, merger with stem migration.
- **Effects:**
  - Ghost-group input to the Denisovan (stem2 in A1, G0 in COUS): **0, 2, 5 or 10%** at 350 ka.
  - Human→Neanderthal flow after the Denisovan split: **0, 1, 3 or 5%** at 250 ka.
  - Grid: COUS and A1 4 × 4; COUS5 4 × 2 (flow 0 or 3%). COUS also has the stage O baseline with 2% at 100 ka (Kuhlwilm et al. 2016), with and without 5% Denisovan input.
  - The Denisovan splits from the Neanderthal lineage 420 ka, Ne 2,500, sampled 70 ka.
  - 42 configurations × 40 chunks × 5 Mb (200 Mb each), 1,680 chunks. Seeds md5("P|model|config").
- **TRACE-like caller (a proxy, not TRACE; stage D rule):**
  - It runs on the **true** genealogy of the modern samples (TRACE uses SINGER-inferred ones).
  - A haplotype is called "ghost" where its branch crossing 420 ka (14,483 generations) is longer than a threshold. Merged segments must be ≥50 kb.
  - Shared = 1-kb bins called in ≥1 haplotype of each of YRI, CEU and CHB. A deep 10-kb window counts as TRACE-like when ≥50% of its bins are shared.
  - **Strict** threshold (primary): 37,500 generations, the shortest a true COUS ghost-group branch can be. It calls 3.7–4.9% of the genome in COUS, 1.3–2.5% in COUS5 and 0% in A1; the real TRACE shared set covers 0.86%.
  - **Loose** threshold: 25,000 generations, as in stage D. It calls 7–9%, 3–4% and ≤0.7%.
  - Archaic labelling of called segments is not applied. TRACE's HMM, its EM-fitted emissions and its FDR control are not reproduced.
- **Statistic, filters and jackknife:** as stages I–O. Africa-private = minor-clade non-African frequency <1%; depth ≥ the configuration's own median d_XY/π. Delete-one-chunk jackknife.
- **Joint fit:** z = (sim − real)/√(SE_real² + SE_sim²).
  - 2-target χ²: private dA and TRACE-like dA. It fits if p > 0.05, i.e. χ² < 5.99.
  - 6-target χ²: also absolute A for both archaics in both classes.
  - "Realistic" = 2–5% ghost-group input to the Denisovan (a few per cent has been reported for unknown deep archaic ancestry in the Denisovan; Prüfer et al. 2014, not re-read) and 1–5% human→Neanderthal flow (Kuhlwilm et al. 2016 and later estimates).

## Results (dA ± 1 SE; full table in stageP/results/analyze_P_stdout.txt and stageP_combined.json)
- **No configuration reproduces the private excess.**
  - The largest private dA in the whole grid is **+0.11 ± 0.04** (COUS, 10% Denisovan input + 5% flow, outside the realistic box).
  - Inside the realistic box, COUS gives −0.06 to +0.06 (SE 0.03–0.05): mean about 0.00, against the real +0.25 ± 0.10.
  - COUS5 is −0.07 to −0.01 everywhere. A1 is −0.06 to +0.07.
  - Every configuration sits 1.3–3.1 combined SEs below the real value; in the realistic box it is 1.8–2.8.
- **Every baseline that makes TRACE-like calls reproduces the TRACE-shared ~0.** COUS strict dA ranges from −0.05 to +0.12, COUS5 from −0.14 to +0.08 (|z| ≤ 1.4). This is easy to match, because the models predict about 0 for both classes.
- **The Ragsdale baseline makes essentially no TRACE-like shared calls:** 0 strict windows of about 500 deep windows per configuration, and 2–17 loose ones. Its TRACE-side fit cannot be evaluated, and it fails the premise that TRACE sees a shared ghost signal.
- **Joint 2-target fit inside the realistic box (COUS, strict):**
  - Only two cells pass p > 0.05: 2% Denisovan input + 1% flow (χ² 3.4, p = 0.18; private +0.06 ± 0.04, TRACE −0.01 ± 0.05) and 5% + 3% (χ² 4.9, p = 0.09; private +0.02 ± 0.04, TRACE −0.00 ± 0.07).
  - They pass only because the real private CI is wide (its lower end is +0.05). Their private z is −1.8 and −2.2. They do not reproduce the excess.
  - The no-effect baseline does about as well (χ² 5.7, p = 0.06).
  - The 6-target χ² gives the same picture: the same two cells have p6 about 0.35. COUS5 fails everywhere (p ≤ 0.04).
- **Stage O's +0.15 ± 0.05 at 10% Denisovan input did not replicate.** Here 10% gives +0.07 ± 0.04, with fresh seeds and the 100-ka flow removed. Stage O's moderate-input effect was probably partly noise. The 30% diagnostic was not rerun.

## Plain verdict (untested hypothesis)
- Mainstream single-ghost-group models (Cousins-like and Ragsdale), with plausible Denisovan-side and Neanderthal-side gene flow combined, predict a Vindija − Denisova dA of about 0 in **both** Africa-private and TRACE-like windows.
- The real data match them in TRACE windows (about 0) but not in private windows (+0.25, about 2.5 SE above the models).
- So the private-window excess stays unexplained by "same line" models.
- **Odds: a small shift toward "separate lines, or some unmodelled factor"** (including an unrecognised data artefact), not a decisive one. The tension is about 2–2.5σ, rests on one statistic, and uses a proxy TRACE caller.
- A caveat that cuts the other way: stage L2's simulations of a West-Africa-only ghost group (G450) also gave about 0. So no model tried so far, same line or separate, produces the excess. That weakens how much it can favour "separate lines".

## Caveats
- The TRACE-like caller is a proxy on true genealogies. Its shared genome fraction is 2–6× the real one in the COUS models.
- Simulated windows are not the real windows. Absolute A differs from the real values (COUS private A about +0.4–0.5 versus real +0.30/+0.54).
- The Denisovan and Neanderthal histories are simplified: single pulses at fixed times (350 ka and 250 ka), no Neanderthal population structure, no later Denisovan waves.
- 40 chunks per configuration gives SEs of 0.03–0.05 for private dA and 0.05–0.09 for TRACE-like dA.

## Resources
- **Download:** 0 GB.
- **Compute:** 1,680 chunks in about 49 min of wall time on 4 workers. Box-wide RAM about 3.7 GB used. Peak scratch 409 MB, deleted (simulation JSONs plus the stage-P-only venv).
- **Rule events:**
  - One code bug: a print-format TypeError stopped the first launch after a few chunks. It was fixed and did not recur. It was not the same error twice.
  - My session was interrupted at about 06:15 ET; the background job finished on its own.

## Files
- **Code:** stageP/{sim_P,analyze_P,plot_P}.py
- **Results:** stageP/results/stageP_combined.json, analyze_P_stdout.txt, run1.log
- **Plot:** stageP_combined.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*

## Sources
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T, Scally A, Durbin R 2025. Nature Genetics (cobraa).
- Zhang et al. 2026. Science 393, doi:10.1126/science.aef8874 (TRACE; under review at the time of writing).
- Prüfer K et al. 2014. Nature 505:43.
- Kuhlwilm M et al. 2016. Nature 530:429.
- Kelleher J et al. 2016 and Baumdicker F et al. 2022 (msprime); Gower G et al. 2022 (demes).
- Gravel S et al. 2011. PNAS 108:11983.
- Stage D, K, L2, M, N and O READMEs in this folder.
