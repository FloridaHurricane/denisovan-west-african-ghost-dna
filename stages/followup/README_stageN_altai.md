# Stage N: does the Altai Neanderthal show the Vindija-specific excess? (UNTESTED HYPOTHESIS)

Run 17 Dec 2026, about 04:25–05:00 ET, on the shared box. Everything here is exploratory work on an **untested hypothesis**. A "ghost group" means an unsampled lineage, not a named species. Free tools only; paid or AI Studio calls: 0.

**Question.** Stages K and L2 found that Africa-private deep-clade windows look more outgroup-like with Vindija 33.19 than with the Altai Denisovan: a paired Vindija−Denisova difference in A of +0.25 to +0.26. Stage M found that human→Neanderthal gene flow of 1–10% does not reproduce it. Is it specific to Vindija (a data or filter effect), or does a second Neanderthal show it (Neanderthal-lineage-wide)? Stage N also runs the simple data checks: call mask, genotype quality, depth, heterozygous calls and reference bias.

## Data and licences (all open)
- **Archaic genotypes, hg19:** snpAD re-calls of Altai Neanderthal, Vindija 33.19 and Altai Denisovan (Prüfer et al. 2017, Science 358:655; Altai Neanderthal: Prüfer et al. 2014, Nature 505:43; Denisovan: Meyer et al. 2012, Science 338:222).
  - All three come from one pipeline and one filter: snpAD genotypes, MQ ≥ 25 and the Li 35-mer mappability mask. MPI-EVA's README (https://cdna.eva.mpg.de/neandertal/Vindija/VCF/README) describes this.
  - They are in the same directory, `/neandertal/Vindija/VCF/{Altai,Vindija33.19,Denisova}/chr*_mq25_mapab100.vcf.gz`.
- **Terms, verified 17 Dec 2026:** the MPI-EVA Neandertal genome page (https://www.eva.mpg.de/genetics/genome-projects/neandertal/, "Use of the genome sequence data", last updated 19 May 2015) and the Vindija README both say "All data is made freely available", with a request to observe the Ft. Lauderdale principles. Those principles give the producers the first presentation and the first genome-wide analysis. Individual genes or features can be used freely. The Altai directory itself carries no separate licence file, so I take the same terms as stated on that page. Citations are in Sources.
- **San+Mbuti target (GRCh38):** gnomAD HGDP+1KG phased v2 BCFs, read with the byte-clipped fetcher. HGDP terms: "freely available with no restrictions" (Bergström et al. 2020, Science 367:eaay5012).
- **Yoruba target (hg19):** 1000 Genomes phase 3, 108 YRI individuals (216 haplotypes), EPO ancestral allele (1000 Genomes Project Consortium 2015, Nature 526:68).
- **Windows:** the same 10-kb windows as before.
  - San+Mbuti: the 485 stage L2 windows, namely 87 Africa-private, 254 TRACE shared_all6 and 144 scan-shared. Of the shared ones, 100 were fetched before the budget limit; the other 44 are not used.
  - Yoruba: the 150 stage I/K Africa-private windows. They are the ones with depth ≥ q50 and an EUR+EAS minor-clade frequency <1%.
  - Vindija per-window counts for the Yoruba windows come from the stage I results. For the San+Mbuti private windows Vindija and Denisova were re-fetched site by site, so the paired comparisons use identical sites.

## Method
- The clade split, the diagnostic sites and N_out/N_in/N_H are exactly stage I's (pol_I.py). The split was re-derived per window and agrees with the stored value (nmin and ndiag) in 436 of 441 San+Mbuti windows and in 150 of 150 Yoruba windows. The 5 mismatches are TRACE units, probably because chimpanzee-chain coverage differs when only a 10-kb region is fetched. Dropping them changes TRACE Altai A from +0.25 to +0.21.
- A = (N_out − N_in)/(N_out + N_in); R = N_out/N_H. 95% CIs and paired differences use a delete-one 1-Mb-block jackknife.
- **Check:** the stage L2 Vindija and Denisova numbers (A +0.54, +0.30; paired +0.25 [+0.05, +0.44]) come out exactly the same here, and the stage K Yoruba paired value (+0.26 [+0.02, +0.50]) is reproduced as well. So the new pipeline reproduces the old results.

## Results
**San+Mbuti target (A [95% CI]; N_out/N_H in brackets)**

| Window set | n | Altai Neanderthal | Vindija 33.19 | Altai Denisovan | Altai − Den | Vin − Den | Altai − Vin |
|---|---|---|---|---|---|---|---|
| TRACE shared_all6 | 254 | +0.25 [+0.08, +0.41] (2.39) | +0.30 [+0.12, +0.49]* | +0.33 [+0.13, +0.54]* | – | −0.03 [−0.17, +0.11]* | – |
| scan shared | 100 of 144 | +0.07 [−0.33, +0.47] (1.18) | +0.19 [−0.04, +0.41]* | +0.26 [−0.09, +0.61]* | – | −0.08 [−0.36, +0.21]* | – |
| **scan Africa-private** | 87 | **+0.53 [+0.32, +0.74]** (3.49) | **+0.54 [+0.35, +0.74]** (4.23) | +0.30 [+0.04, +0.56] (1.65) | **+0.23 [+0.04, +0.43]** | **+0.25 [+0.05, +0.44]** | **−0.01 [−0.06, +0.03]** |
| – minor clade also in YRI (≥2%) | 62 | +0.47 [+0.21, +0.73] | +0.50 [+0.25, +0.74] | +0.19 [−0.13, +0.52] | +0.28 [−0.01, +0.56] | +0.30 [+0.03, +0.57] | −0.02 [−0.10, +0.05] |
| – minor clade absent from YRI | 17 | +0.46 [−0.19, +1.12] | +0.46 | +0.28 | +0.19 [−0.23, +0.60] | +0.19 [−0.23, +0.60] | 0.00 |

\* from stage L2 (same windows; Altai is an unpaired comparison in TRACE and shared). The paired N_out/N_H difference for private windows is Altai−Den +1.84 [−0.09, +3.77] and Vin−Den +2.59 [−0.06, +5.24]; the interval just touches zero because R is noisy.

**Yoruba target (1000 Genomes), Africa-private windows (150, 50 blocks)**

| | Altai Neanderthal | Vindija 33.19 | Altai Denisovan |
|---|---|---|---|
| A | **+0.60 [+0.45, +0.76]** | **+0.60 [+0.44, +0.76]** | +0.34 [+0.13, +0.55] |
| N_out/N_H | 3.41 [1.63, 5.19] | 3.49 [1.63, 5.34] | 1.88 [1.05, 2.72] |

Paired: Altai−Den **+0.27 [+0.02, +0.51]**, Vin−Den +0.26 [+0.02, +0.50], **Altai−Vin +0.00 [−0.03, +0.03]**. The pan-African subset (145 windows) gives the same (Altai−Den +0.27 [+0.02, +0.53]). The West-Africa-only subset has just 5 windows (all three archaics about +0.9) and says nothing.

**Data checks (San+Mbuti private; Yoruba in brackets), paired Altai−Den / Vin−Den in A**

| Check | Altai − Den | Vin − Den |
|---|---|---|
| all sites | +0.23 (+0.27) | +0.25 |
| genotype quality ≥ 100 in the archaic | +0.26 (+0.28) | +0.32 |
| GQ ≥ 150 | +0.39 [+0.16, +0.62] (+0.40 [+0.15, +0.65]) | +0.32 [+0.01, +0.63] |
| depth within 0.5–1.5× the archaic's median | +0.24 (+0.26) | +0.25 |
| drop heterozygous archaic calls | +0.23 (+0.28) | +0.29 |
| strict: common mask + homozygous + GQ ≥ 100 + depth window | +0.26 [+0.06, +0.46] (+0.29 [+0.04, +0.54]) | +0.34 [+0.12, +0.56] |

- **Mask.**
  - The three archaics are called at essentially the same sites. Of about 1,050 diagnostic sites called in each, Altai and Vindija differ at 3, Altai and Denisova at 1, Vindija and Denisova at 4.
  - Yoruba windows: 0 of 1,841 differ.
  - Call fractions at diagnostic sites are 0.672, 0.671 and 0.673, so a differing filter mask is **not** the cause.
- **Quality and depth.**
  - Mean GQ is 192 (Altai), 128 (Vindija) and 139 (Denisova). Mean depth is 50×, 30× and 34×.
  - Heterozygous calls make up 2.6%, 5.1% and 0.5% of calls.
  - Altai has 1.6× Vindija's depth but the same A (+0.53 vs +0.54), so low depth does not drive it.
  - All the filters leave the excess in place, and the highest-GQ subset makes it larger.
- **Reference bias.**
  - Splitting sites by "derived allele = hg19 reference" is collinear with the clade (A +0.96 and −0.58), so it cannot test bias by itself.
  - The derived-call rate by class shows the same split in every window set. At major-clade-derived sites it is Altai 0.77, Vindija 0.80, Denisova 0.62 (441 called sites). At minor-clade-derived sites it is 0.19, 0.19, 0.28 (566 sites).
  - The three genomes were aligned the same way to the same hg19 reference, and the two Neanderthals (different depth) agree, so ordinary reference bias would move all three together.
  - A genome-specific bias (for example, Denisovan library damage) is **not** excluded and cannot be tested with these data.
- **Divergence gradient.** Split by tercile of d_XY between the two clades (cut points about 0.0021 and 0.0028 per bp in San+Mbuti windows, 0.0021 and 0.0027 in Yoruba windows), the excess sits in the deepest third.
  - San+Mbuti, Altai−Den: low +0.02 [−0.36, +0.40], mid +0.12 [−0.12, +0.37], high +0.43 [0.00, +0.85].
  - Yoruba: low +0.13, mid +0.05, high +0.44 [−0.03, +0.90].
  - Denisova's A in the deep third is +0.09 (San+Mbuti) and +0.16 (Yoruba), against about +0.5–0.6 for both Neanderthals.

## What it means (plain verdict)
- **The excess is Neanderthal-lineage-wide, not Vindija-specific.**
  - The Altai Neanderthal reproduces Vindija almost exactly (Altai−Vindija 0.00 to −0.01, CI ±0.03–0.06) in both target populations.
  - Both Neanderthals sit about 0.23–0.27 above the Denisovan.
  - A data or filter problem specific to Vindija is ruled out, as are call mask, genotype quality, depth and heterozygous calls.
  - Ordinary reference bias is unlikely, because the same bias would hit the Denisovan and because Altai's much higher depth makes no difference.
- **What it points to (all untested):**
  - Something that happened before the Altai and Vindija lineages split, or something specific to the Denisovan.
  - Candidates: older human-to-Neanderthal gene flow; Neanderthal-specific structure; or a Denisovan-specific lowering of A (for example, DNA from an unknown deep archaic lineage in the Denisovan genome; Prüfer et al. 2014).
  - Stage M's 1–10% gene-flow simulations did not reproduce it. Those runs did not give the Denisovan its own deep-lineage input, so that alternative has not been simulated.
- **TRACE-shared windows do not show it.** Altai A +0.25 [+0.08, +0.41] sits with Vindija +0.30 and Denisova +0.33 from stage L2 (paired Vin−Den −0.03 in L2). The Neanderthal excess appears in the Africa-private windows (+0.25 to +0.27) but not in the TRACE set, so the two sets differ in how they relate to the Neanderthal lineage even though they look alike against the Denisovan.
- **On "same line vs separate lines": slightly LESS likely the same line, but the effect is small.**
  - Stage L2 found the TRACE and Africa-private windows alike with the Denisovan (more likely the same line).
  - Stage N adds a difference between them that is shared by both Neanderthals, which is hard to blame on one genome.
  - The TRACE/private difference in the Neanderthal excess is about 0.28 (rough 95% CI about +0.04 to +0.52, treating the two sets as independent), so this is not a firm result.
  - Net across L2 and N, the answer has hardly moved.

## Caveats
- The Neanderthal vs Denisovan comparison cannot say which lineage is the odd one out; three genomes do not settle it. Chagyrskaya 8 (Mafessoni et al. 2020) and Mezmaiskaya would add Neanderthal lineages.
- Windows are the stage L2 and stage I selections, so the same selection effects apply (deep, bimodal, depth ≥ q50). Africa-private n = 87 (San+Mbuti) and 150 (Yoruba); the Altai−Den CIs run from about +0.02 to +0.5.
- Scan-shared Altai is on 100 of the 144 windows, because the San+Mbuti fetch hit its 0.55 GB sub-budget. Altai in TRACE and shared windows is an unpaired comparison with the stage L2 Vindija and Denisova values.
- Yoruba TRACE and shared windows were not run (1000 Genomes costs about 0.5 MB more per window).
- Ancestral state is chimpanzee (San+Mbuti, stage L) or EPO (Yoruba); chimpanzee chain coverage is incomplete in some regions.
- The reference-bias check is indirect. All site-level GQ and depth cuts use the snpAD fields, which differ in scale between genomes (Altai GQ saturates higher), so I used each genome's own median depth.

## Bytes and resources
- **Downloaded: 0.791 GB.** San+Mbuti: 0.551 GB (chains, metadata, indexes about 0.02 GB; gnomAD regions plus Altai, Vindija and Denisova over the selected windows). Yoruba: 0.240 GB.
- The target was about 0.7 GB with a 1 GB hard stop. The San+Mbuti part stopped at its own 0.55 GB limit.
- Peak 4 workers box-wide (2 for San+Mbuti, 1 for Yoruba, 1 for stage K2). Peak box-wide RAM about 5.1 GB, my processes under 0.6 GB each.
- Paid or AI Studio calls: 0.

## Files
- **Code:** stageN/{prep_N,fetch_N_san,fetch_N_yri,lib_N,analyze_N,plot_N}.py (fetch_N_san.py is generated by gen_san.py from the stage L2 fetcher).
- **Results:** stageN/results/stageN_altai.json, stageN_altai_exclmismatch.json, analyze_N_stdout.txt
- **Byte logs:** stageN/bytes_N_san.log, bytes_N_yri.log
- **Plot:** [../figures/supporting/stageN_altai.png](../figures/supporting/stageN_altai.png)

## Sources
- Prüfer K et al. 2014. Nature 505:43 (Altai Neanderthal genome).
- Prüfer K et al. 2017. Science 358:655 (Vindija 33.19; snpAD re-calls).
- Meyer M et al. 2012. Science 338:222 (Altai Denisovan).
- MPI-EVA data page: https://www.eva.mpg.de/genetics/genome-projects/neandertal/; README https://cdna.eva.mpg.de/neandertal/Vindija/VCF/README.
- The 1000 Genomes Project Consortium 2015. Nature 526:68.
- Bergström A et al. 2020. Science 367:eaay5012.
- Koenig Z et al. 2024 (gnomAD HGDP+1KG).
- Kuhlwilm M et al. 2016. Nature 530:429.
- Mafessoni F et al. 2020. PNAS 117:15132 (Chagyrskaya 8; suggested next genome; details not re-read).
- Durvasula A & Sankararaman S 2020. Sci Adv 6:eaax5097.
- Zhang et al. 2026. Science 393 (TRACE; under review at the time of writing).
- Stage K, L2 and M READMEs in this folder.
