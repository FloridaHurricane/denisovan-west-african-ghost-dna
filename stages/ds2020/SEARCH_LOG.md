# SEARCH_LOG: Durvasula & Sankararaman 2020 ArchIE calls (16 Dec 2026, ~02:30-02:45 ET)

## RESULT: FOUND. Authors' own release, YRI + MSL (not ESN/GWD).
- Source: github.com/sriramlab/afr_archaic_maps (README: "Data from Durvasula and Sankararaman 2020", author Arun Durvasula, files dated 5 Mar 2019; repo last pushed 23 Jul 2021)
- Link in README: https://drive.google.com/file/d/1Q7iEdjCf7d4HnI65_JzjIYnsDP8G0Iy8/view  (public, no login)
- File: afr_archaic_maps_release.zip, 112,943,304 bytes (108 MB), sha256 d945eb21512d7a11b2c4cb3b7dd5102dedb004f366628226e31f114901412419
- Saved: /workspace/ghost-dna/ds2020/afr_archaic_maps_release.zip and extracted /workspace/ghost-dna/ds2020/afr_archaic_maps_release/
- License: none stated on the data, repo or Drive file (repo license = null). Paper itself is CC BY-NC 4.0. Treat as authors' public release for non-commercial research; cite the paper.
- Genome build: not stated in README. Inferred GRCh37/hg19 (chr1 max window end 249,260,177 > hg38 chr1 length; chr22 51,250,075). 50 kb windows, 50 kb step, windows start at x10176.
- Files (sha256):
  - YRI.bed.gz 55,426,689 B  6555bd4683daff17c6d018ff8c8c1a671d5ec1ad29b5330fdf076b8f63a63287 : 5,388,000 rows = 53,880 windows x 100 haplotypes (50 individuals x2), 22 autosomes (no X)
  - MSL.bed.gz 57,308,942 B  061a226cf36ee2609339b6ac8783a2b3a508060968116c2297ba2310a579f182 : 5,593,200 rows = 55,932 windows x 100 haplotypes, 22 autosomes
  - YRI-freq-map.bed (46,409 windows) sha256 64a7bc7447c243c613a063dca5e5ab1c4fc3a93496260dcb7b6da3b067861186; MSL-freq-map.bed (46,517 windows) sha256 f605b02ecfbf (see note) (full hashes in 'sha256sum' of the folder)
  - README
- Columns .bed.gz: chr, start, end, p_arch (ArchIE probability), id (1000G ID, appears twice per person), mask (1000G strict-mask overlap fraction)
- Columns freq-map: chr, start, end, freq = fraction of haplotypes archaic at P>=0.9999 and mask>=0.7
- Quick counts: rows passing P>=0.9999 & mask>=0.7: YRI 32,086; MSL 34,470. Freq-map nonzero windows: YRI 5,154 (max freq 0.84, mean 0.0068); MSL 5,500 (max 0.88, mean 0.0073). Max 0.84 fits the 67-83% D&S gene figures we saw earlier.
- Caveat: windows are 50 kb, not merged segments; ArchIE's calls here are per-window probabilities. ESN and GWD not included.

## Routes tried
1. Wayback/CDX: CDX queries (domain, /public/) failed twice with "Send failure: Broken pipe" -> route stopped. Availability API: only closest snapshot 2020-02-13 of /public/ (the 973-byte index); no snapshot for bare host, sriramlab.cs.ucla.edu, sriram.cs.ucla.edu. Snapshot fetch: curl "Empty reply", webFetch "no stored copy". archive.ph: "No results". sriramlab.github.io: 404. Live sriramlab.cass.idre.ucla.edu, sriramlab.cs.ucla.edu, sriram.cs.ucla.edu: connection dropped (curl 35). No need to go further.
2. Durvasula pages/code: GitHub users durvasula, arundurvasula (his repos: archie2 = training code only, no data; website, GxE, etc.). sriramlab org: **afr_archaic_maps = the hit.** ArchIE repo: code only, no license, no precomputed calls.
3. Later papers / archives: Zenodo searches (ArchIE; D&S ghost introgression; archaic local ancestry YRI MSL) gave nothing relevant except TRACE (already have). Figshare search nothing relevant. GitHub repo search "ArchIE archaic introgression" returned 0; GitHub code search returned nothing for 'afr_archaic_maps'. Not exhaustive for 2021-2026 papers; not pursued further since the original release was found. Thesis / Dryad / OSF not searched.
4. millertariq1/archaic-introgression-africa: created Sep 2025, no license, 33 KB, README says own independent project (1000G WA vs archaic, D-stats). Contains NO D&S calls: template result files (qc_summary blanks, empty candidates TSV), one chr21/22 notebook. Not a source.
5. AI Studio gemini-4-neon: 2 calls (1st empty because reasoning used the token cap; 2nd answered). See /workspace/ghost-dna/ai-studio/raw-ds2020-neon.md. It said ESN/GWD ArchIE calls: none known; reuse papers: uncertain; offered IBDmix (real, GPL-3.0, Neanderthal-type calls, 40 MB tarball in Princeton repo, not downloaded), Li 2024, ARGweaver-D (no URLs). Its one confident location (sriramlab/afr_archaic_maps) is real.
6. Fallback precomputed ArchIE: only this release. ArchIE repo has none. IBDmix calls on 1000G exist but are Neanderthal/Denisovan, not ghost.

Scratch deleted. Nobody contacted. No emails sent.

## Update 16 Dec 2026 (see ../subtract/README.md)
- Build re-verified across all 22 autosomes: GRCh37/hg19. The per-haplotype max window ends are within -94/+32 kb of the hg19 lengths and off by up to ±2.8 Mb from hg38. The freq map ends earlier only because masked windows are dropped.
- Quirk: the freq map sits one 50 kb window to the right of the per-haplotype files (r=0.92 at that offset). The paper's Table 1 gene frequencies match the freq map.
