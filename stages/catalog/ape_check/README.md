# Great-ape check of the 34 Denisovan-looking stretches (18 Dec 2026). Untested hypothesis

**Status: untested hypothesis work, not yet peer-reviewed or independently confirmed.**

Question: are the 34 Denisovan-looking stretches in our verified catalog old because those spots simply change faster than average, and does the rare African version look like an old leftover from before the human-ape split?

## Methods

- Ape divergence: Ensembl REST EPO primate alignments (GRCh38) for human, chimp, bonobo, gorilla and orangutan; fraction of differing letters where both have A/C/G/T. Same method as [catalog/followup2](../followup2/).
- Age: uncalibrated age = catalog block-vs-ordinary difference per 10 kb x 0.10 Ma. Ape-calibrated age = uncalibrated age / (stretch ape divergence / baseline ape divergence). This reproduces the earlier block D ages (3.42 Ma uncalibrated, 3.41 Ma gorilla-calibrated, 3.17 Ma orangutan-calibrated).
- African versions: block vs ordinary African copies from gnomAD HGDP+1KG phased haplotypes (African samples), grouped as in the catalog.
- Ape-like letters: at sites where the block and ordinary versions differ strongly, the ancestral letter is the ape consensus; we counted how often each version carries it.
- "Possible fast-mutating spot": mean gorilla/orangutan divergence ratio at least 1.25 (ape-calibrated age drops by 20% or more).

## Results

- Median age across the 34: **3.16 Ma uncalibrated**, **2.76 Ma ape-calibrated** (gorilla 2.75, orangutan 2.85).
- After ape calibration, **14 of 34** are 3 Ma or older, **25 of 34** are 2.5 Ma or older, and 32 of 34 are 2 Ma or older.
- **6** stretches are possible fast-mutating spots and 2 more are mildly raised; 2 have low ape divergence.
- **0** stretches look like leftovers from before the human-ape split. In 28 of 34, the block version carries the ape-like letter at fewer than half of the differing sites, so the block version is mostly the changed (newer) version, not an ancient ape-like leftover.
- chr10 block D: 3.41 Ma gorilla-calibrated, 3.17 Ma orangutan-calibrated.

## Sources (open data)

- Ensembl REST API EPO primate alignments, https://rest.ensembl.org/alignment/region/human/ (Ensembl Compara; Herrero et al. 2016, *Database*).
- gnomAD HGDP+1KG phased haplotypes v2 (GRCh38), https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/ (Koenig et al. 2024; Bergstrom et al. 2020, *Science* 367:eaay5012; 1000 Genomes Project Consortium 2015, *Nature* 526:68).
- About 48 MB downloaded for this check.

## Files

- `fetch_epo.py`, `fetch_base_bonobo.py`, `fetch_haps.py`: stream the ape alignments, baseline windows and haplotypes (fetched slices are not stored here).
- `groups.py`: defines block vs ordinary African copies.
- `analyze_ape.py`, `analyze_final.py`: divergence, ages and ape-letter counts.
- `write_outputs.py`: writes `ape_check_34.tsv`, `ape_check_summary.json` and `ape_check_34.png`.
- Dependencies already in this repo: [trace-zenodo/catalog203.tsv](../../trace-zenodo/catalog203.tsv), [catalog/results/tier2_verified.jsonl](../results/tier2_verified.jsonl), [catalog/followup2/results/mut_local_divergence.json](../followup2/results/mut_local_divergence.json), [followup/stageZ9/results/baseline_360.jsonl](../../followup/stageZ9/results/baseline_360.jsonl).
