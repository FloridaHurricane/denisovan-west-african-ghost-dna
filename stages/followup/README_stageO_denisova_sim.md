# Stage O: can a Denisovan-only effect make the Neanderthal-minus-Denisovan excess? (msprime; UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 05:05–05:30 ET, on the shared box. Simulations only: **0 GB downloaded**, no paid or AI Studio calls, no cloud agents. A "ghost group" means an unsampled lineage, not a named species.

**Question.** Stage N found that both Neanderthals (Altai, Vindija) show higher outgroup-polarity A than the Altai Denisovan in Africa-private windows (Altai−Denisova +0.23 [+0.04, +0.43] San+Mbuti, +0.27 [+0.02, +0.51] Yoruba), but not in TRACE-shared windows (Vindija−Denisova −0.03 [−0.17, +0.11], stage L2). Stage M showed that human→Neanderthal gene flow of 1–10% does not reproduce it. Can an effect that acts **only on the Denisovan** lower the Denisovan A and do the same, with no excess in shared windows?

## Design (stageO/sim_O.py)
- **Baselines (single source):** A1 = Ragsdale et al. 2023 merger-with-stem-migration (demes); COUS = Cousins-like deep structure (ghost group split 1.5 Ma, 20% admixture at 300 ka into all modern humans). Same samples, 10-kb windows, statistic and call rates (Vindija 69%, Denisova 65%) as stage M. 40 × 5 Mb chunks per configuration (200 Mb). Seeds are md5-based and reproducible.
- **Denisovan-only effects** (the sampled Vindija-like Neanderthal never receives them; the Denisovan splits from the Neanderthal lineage 420 ka, is sampled 70 ka):
  - *ghost-group input (g2d):* pulse from the African ghost group lineage into the Denisovan: stem2 in A1, G0 in COUS. Sizes 1, 3, 5, 10, 20, 30%; times 250, 350, 400 ka. In COUS this is the same ghost group that supplies the minor clades in Africans.
  - *separate deep ghost group (sup):* a ghost group "SUP" that split from stem2 1.0 or 1.4 Ma ago gives 3, 10 or 20% to the Denisovan at 250 ka (a superarchaic-like input; Prüfer et al. 2014 reported unknown deep archaic ancestry in the Denisovan genome; size and date not re-read).
  - *deep outgroup input (supout):* SUP splits at the root (1.653 Ma), 10%.
  - *demography only:* Denisovan split 500 ka instead of 420 ka, and Denisovan Ne 500 or 10,000 instead of 2,500.
- **Statistic:** as stage M (stage I's polarity A and N_out/N_H), per class: **Africa-private** (minor-clade non-African frequency <1%) and **shared** (≥2%, the stand-in for TRACE-shared windows). Paired Vindija−Denisova difference dA with a delete-one-5-Mb-chunk jackknife.
- **Real target (stages L2, N):** private dA +0.23 to +0.27 (95% CIs about +0.05 to +0.45); TRACE/shared dA −0.03 [−0.17, +0.11] (San+Mbuti, stage L2), −0.11 [−0.22, −0.01] (Yoruba TRACE, stage K).

## Results (dA = Vindija − Denisova in A, ± 1 SE; priv = Africa-private, sh = shared)
| Effect | Ragsdale priv / sh | Cousins-like priv / sh |
|---|---|---|
| none (baseline) | +0.02 ± 0.04 / −0.05 ± 0.03 | +0.02 ± 0.03 / −0.02 ± 0.02 |
| ghost-group input 1% (250 ka) | +0.01 / +0.02 | 0.00 / 0.00 |
| 3% | +0.03 / −0.07 | −0.04 / −0.01 |
| 10% (250 ka) | +0.04 ± 0.05 / −0.04 | **+0.14 ± 0.04** / +0.05 ± 0.03 |
| 20% (250 ka) | −0.01 / +0.03 | **+0.13 ± 0.05** / +0.07 ± 0.03 |
| 5% (350 ka) | – | +0.05 ± 0.03 / −0.01 |
| 10% (350 ka) | +0.10 ± 0.06 / −0.04 | **+0.15 ± 0.05** / 0.00 ± 0.02 |
| 20% (350 ka) | −0.02 / −0.04 | **+0.16 ± 0.06** / +0.08 ± 0.03 |
| 30% (350 ka) | 0.00 ± 0.06 / −0.06 | **+0.25 ± 0.06** / +0.06 ± 0.03 |
| 10% (400 ka) | – | +0.09 ± 0.04 / +0.02 |
| separate deep ghost group, 1.0 Ma: 3 / 10 / 20% | +0.02 / +0.08 / +0.05 | – |
| separate deep ghost group, 1.4 Ma: 3 / 10 / 20% | +0.02 / +0.09 / +0.04 | – |
| deep outgroup input (root), 10% | +0.04 / +0.01 | – |
| Denisovan split 500 ka | −0.06 / 0.00 | −0.08 / −0.08 |
| Denisovan Ne 500 | −0.10 ± 0.04 / −0.03 | +0.02 / −0.04 |
| Denisovan Ne 10,000 | +0.03 / +0.02 | −0.05 / −0.03 |

(Every configuration, with A, N_out/N_H and the private-minus-shared contrast, is in stageO/results/stageO_denisova_sim.json and analyze_O_stdout.txt.)

## What it means (plain verdict)
- **Under the Ragsdale baseline no Denisovan-only effect works.** The best private dA is +0.10 ± 0.06 (10% from stem2 at 350 ka). Separate deep ghost groups reach at most +0.09 ± 0.05, and the outgroup input and the demography changes give nothing (−0.10 to +0.04).
- **Under the Cousins-like baseline a Denisovan-only input from the same ghost group can work, but only if it is large.**
  - 10–20% gives +0.13 to +0.16 (SE 0.04–0.06) in private windows and +0.00 to +0.08 in shared ones. The private/shared contrast is +0.09 to +0.15 (SE about 0.05), so it is selective, as in the real data.
  - Only **30%** reaches the real point estimate (+0.25 ± 0.06; shared +0.06 ± 0.03).
  - 10–20% sits inside the real CI but below its centre; 30% is several times the few-per-cent deep-archaic input that has been reported for the Denisovan (Prüfer et al. 2014; not re-read for this stage).
  - It also has to come from the same ghost group that the African minor clades come from, in a baseline whose absolute A is already higher than the data.
- **So the answer to the question is: only partly, and not plausibly.** Lowering the Denisovan's A alone does not reproduce +0.25 at plausible sizes, in either baseline. Together with stage M (human→Neanderthal gene flow of 1–10% also fails), neither simple single-source story explains the Africa-private Neanderthal excess.
- **On "same line vs separate lines": the odds barely change.**
  - It leans very slightly toward "same line", because a single-ghost-group baseline (Cousins-like) can produce a private-selective excess without a second ghost group, and a Denisovan-only effect can be fully selective for private windows.
  - It leans slightly the other way because the size needed is implausible and the Ragsdale baseline cannot do it.
  - Net with stage N (slightly less likely the same line): essentially unchanged, a small lean toward "separate lines or an unmodelled extra source".

## Caveats
- Simulated windows are not the real windows. "Shared" is a non-African-frequency stand-in for TRACE-shared. Absolute A differs between baselines (Cousins-like private A about 0.46, Ragsdale about 0.25) and from the real values, so only the Vindija−Denisova differences and the private-versus-shared contrasts are compared.
- The Denisovan is a simple branch (split 420 ka, Ne 2,500, no other flow). Real Denisovan history has several introgression waves. Neanderthal-side and Denisovan-side effects were not combined.
- With 40 chunks the SEs are 0.03–0.06; configurations within about 0.1 of each other are not separable.
- The 30% pulse is a diagnostic far outside the reported range, not a model of record. The ghost group in both baselines is a modelling device.

## Resources
0 GB downloaded; 1,240 chunks (31 configurations × 40). Peak 4 workers; peak box-wide RAM about 4 GB (my processes under 0.6 GB each). Paid or AI Studio calls 0.

## Files
- **Code:** stageO/{sim_O,analyze_O,plot_O}.py
- **Results:** stageO/results/stageO_denisova_sim.json, analyze_O_stdout.txt
- **Plot:** stageO_denisova_sim.png *(removed during AI curation as outdated — see [CHARTS.md](../CHARTS.md))*

## Sources
- Ragsdale AP et al. 2023. Nature 617:755.
- Cousins T et al. 2025 (deep structure model).
- Prüfer K et al. 2014. Nature 505:43.
- Kuhlwilm M et al. 2016. Nature 530:429.
- Kelleher J et al. 2016 and Baumdicker F et al. 2022 (msprime); Gower G et al. 2022 (demes).
- Gravel S et al. 2011. PNAS 108:11983.
- Stage K, L2, M and N READMEs in this folder. Zhang et al. 2026, Science 393 (TRACE; under review at the time of writing).
