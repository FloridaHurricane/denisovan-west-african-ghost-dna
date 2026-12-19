# Genome-Wide Catalog of Deep Archaic-Matching Stretches — Plan

**Date:** 17 Dec 2026  
**Status:** Approved for immediate execution (new downloads ~1.1 GB <= 2.0 GB threshold; peak scratch < 60 MB << 5 GB cap).  
**Framing:** Everything here is an **untested hypothesis**, using openly licensed public data and free local Python on the shared box.

---

## 1. Goal & Why This Catalog Is Needed
Stage Z5 counted African-restricted stretches with **very small** distances to the Altai Denisovan (`<=3.0` or `<=5.0` differences per 10 kb) to test a recent (50–250 ka) Denisovan-side mixing pulse. However, **chr10 block D** itself (`hg19 chr10:66,424,408–66,458,668`; 34.3 kb) has a much deeper split (~4.2–4.8 Ma from ordinary humans; ~1.1–2.4 Ma from Altai Denisovan, ~19.9 differences/10 kb across full callable bases) — so it did not even fall inside Stage Z5's `<=5.0/10 kb` hit list.

This catalog performs a **uniform, genome-wide search across all 22 autosomes** for **all D-like stretches**:
- **Long:** 20–34 kb windows (matched against local shuffling rate in cM/Mb).
- **African-restricted:** Carried by a distinct minor African group (frequency >= 8% in Africa; ~0% in Europe, East Asia, and South Asia).
- **Deeply split:** Large genetic gap between the minor African stretch and ordinary Africans (dated in years and calibrated against the local human–chimp divergence rate `d_HC` to rule out mutation-rate hotspots).
- **Archaic-classified (unbiased across all four types):**
  1. **Denisovan-specific** (like `chr10 block D`)
  2. **Neanderthal-specific** (like `KCNIP4` from Stage Z8)
  3. **Both-archaic / general ancient pre-split** (equally close to Denisovan and Neanderthal)
  4. **Neither-archaic / deep African ghost** (like `MUC7`)

Finally, we rank `chr10 block D` against the full genome-wide catalog and compare the empirical count against the **ancient-leftover** vs. **ancient-mixing** simulation predictions from Stage Z11 (empirical HapMap II genetic map `msprime` simulations).

---

## 2. Method (Two-Tier Pipeline)

### Step 0 — Reuse Cached Whole-Genome Screen (0 MB new download)
- Reuse `/workspace/ghost-dna/followup/stageZ5/results/sites_2kb.npz` (3.9 MB on disk), which already bins all **77,818,345** biallelic autosomal SNVs from 1000 Genomes Phase 3 (`v5c`, GRCh37/hg19) into 1,440,549 two-kb bins across chr1–22.
- Extract the **complete, deduplicated union of 458 candidate loci** across all 22 autosomes:
  - **343 loci:** 100% genome-wide census of 34-kb windows with `>=50` Africa-private SNVs (`AFR_AF >= 0.10`, `0%` EUR/EAS/SAS; includes `chr10 block D` at 87 SNVs).
  - **+37 loci:** Additional non-overlapping 20-kb windows with `>=42` Africa-private SNVs (`AFR_AF >= 0.10`, `0%` OOA) to capture shorter tracts in higher-shuffling regions.
  - **+78 loci:** Additional non-overlapping 34-kb windows with `>=65` Africa-private SNVs at `AFR_AF >= 0.08, 0% OOA` (captures 8–10% frequency tracts such as `KCNIP4`).
  - Plus **2 positive-control reference loci** (`MUC7` on chr4 and exact `chr10 block D` coordinates) for direct calibration.

### Step 1 — Tier 1 Genome-Wide Archaic & Deep-Split Screen (458 loci)
For every locus (using HTTP byte-range streaming via tabix `.tbi` indexes, max 4 workers, RAM < 1.5 GB):
- Stream **1000 Genomes Phase 3** phased genotypes (`v5b`, GRCh37/hg19; 661 AFR = 1,322 copies; 1,496 EUR+EAS+SAS = 2,992 copies).
- Stream **Altai Denisovan** (`mq25_mapab100`, EVA hg19) and **Vindija 33.19 Neanderthal** (`mq25_mapab100`, EVA hg19).
- Require `>= 12,000` jointly callable bases (or `>= 8,000` for 20-kb windows).
- Partition African copies into the **minor African stretch (Blk)** vs. **ordinary Africans (OrdA)** using the exact two-cluster haplotype split, and verify African restriction (`OOA` carrier fraction `<= 1%`).
- Compute full-callable distances (`diffs/10 kb`): `d(Blk, OrdA)`, `d(Blk, Den)`, `d(Blk, Vin)`, `d(OrdA, Den)`, `d(OrdA, Vin)`, and archaic-closeness advantages:
  - `Den_adv = d(OrdA, Den) - d(Blk, Den)` (positive = minor African stretch is closer to Denisovan than ordinary Africans are)
  - `Vin_adv = d(OrdA, Vin) - d(Blk, Vin)` (positive = minor African stretch is closer to Neanderthal than ordinary Africans are)
  - `Den_vs_Vin = d(Blk, Vin) - d(Blk, Den)` (positive = Denisovan-specific; negative = Neanderthal-specific)

### Step 2 — Tier 2 Deep Verification, Molecular Clock, Outgroup Polarization & Confounder Filtering (Top ~70–90 loci)
For every locus passing Tier 1's deep-split & archaic-closer screen (plus top deep-ghost controls and `chr10 block D`, `KCNIP4`, `MUC7`):
- Stream **Altai Neanderthal** (`mq25_mapab100`, EVA hg19) to confirm Neanderthal consistency.
- Fetch **Ensembl EPO primate alignments** (human, chimpanzee, gorilla, orangutan) to:
  1. Compute local human–chimp divergence (`d_HC`) and calibrate all split times (`t_Blk_OrdA_cal`, `t_Blk_Den_cal`, `t_Blk_Vin_cal`) against the 360-window genome-wide random baseline (`stageZ9/results/baseline_360.jsonl`).
  2. Polarize every polymorphic site into ancestral vs. derived (new) mutations, counting **shared new mutations** between the minor African stretch and Denisovan-only, Neanderthal-only, or both archaics.
- Annotate every passing locus with:
  - **UCSC Segmental Duplications (`genomicSuperDups`)** to flag and filter out copy-trap false positives.
  - **HapMap II GRCh37 local shuffling rate (cM/Mb)** to test coldspot enrichment and compute expected tract survival.
  - **UCSC RefSeq gene overlaps** (plain-English genomic context).

### Step 3 — Comparison vs. Ancient-Leftover & Mixing Models + Chart & Repo Mirror
- Compare the verified genome-wide count of D-like stretches (Denisovan-specific, Neanderthal-specific, Both-archaic, and Neither/ghost) against the Stage Z11 empirical-map `msprime` expectations (neutral ancient leftover vs. Denisovan-side mixing).
- Produce a clear, plain-English summary README and publication-quality multi-panel chart in `/workspace/ghost-dna/catalog/`.
- Mirror to `/workspace/ghost-dna/github-archive/`, curate chart placement via `curate_new_chart.py`, update `README.md`, `PROGRESS.md`, and `CHARTS.md`, rebase, and push.

---

## 3. Datasets, Download Budget, Disk & Runtime Estimate

| Dataset (Openly Licensed) | Access Method | Est. New Download |
|---|---|---:|
| `stageZ5/results/sites_2kb.npz` (1000G Phase 3, 77.8M SNVs) | Already on disk | **0 MB** |
| `stageZ9/results/baseline_360.jsonl` & `stageZ11/results/` | Already on disk | **0 MB** |
| Tabix `.tbi` indexes (1000G, Den, Vin, Alt; chr1–22) | Direct download into `scratch/` | ~10 MB |
| 1000 Genomes Phase 3 genotypes (`v5b`, hg19) — 458 windows | HTTP byte-range streaming | ~185 MB |
| Altai Denisovan (`mq25_mapab100`, EVA hg19) — 458 windows | HTTP byte-range streaming | ~390 MB |
| Vindija 33.19 Neanderthal (`mq25_mapab100`, EVA hg19) — 458 windows | HTTP byte-range streaming | ~390 MB |
| Altai Neanderthal (`mq25_mapab100`, EVA hg19) — ~80 Tier 2 windows | HTTP byte-range streaming | ~70 MB |
| Ensembl EPO primate alignments — ~80 Tier 2 windows | Ensembl REST API | ~15 MB |
| HapMap II GRCh37 genetic map + UCSC SegDup & RefSeq | Direct download / REST API | ~25 MB |
| **Total Estimated New Download** | **Hard cap: 1.80 GB** | **~1.09 GB** |

- **Cumulative project downloads after completion:** ~54.9 GB / 75.0 GB cap.
- **Peak scratch disk use:** < 60 MB (well under the 5 GB cap); all scratch deleted after completion, keeping < 5 MB of compact results + chart.
- **RAM / CPU:** < 1.5 GB RAM, max 4 worker threads.
- **Estimated Runtime:** ~15–20 minutes total (~6–8 min Tier 1, ~4–6 min Tier 2, ~5 min analysis/chart/git).
