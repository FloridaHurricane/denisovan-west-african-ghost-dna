# Raw gemini-4-neon answers, D&S 2020 file search (16 Dec 2026)
Calls: 2 (call 1 returned empty text: MAX_TOKENS consumed by hidden reasoning; call 2 retried with 12000-token cap). Public-science prompt only.

## Prompt
Asked: (1) are ESN/GWD ArchIE calls public; (2) later 2021-2026 papers that reused/redistributed the YRI/MSL maps and where deposited; (3) other open precomputed ArchIE/archaic calls for 1000G African pops. Told it we already had the authors' Drive release.

## Call 2 answer (verbatim)
**(1) Public ESN and GWD ArchIE segment calls**
- **None known publicly.** Although Durvasula & Sankararaman (2020, *Science Advances*) analyzed YRI, MSL, ESN, and GWD, their public release linked from `https://github.com/sriramlab/afr_archaic_maps` covers YRI and MSL. I know of no public precomputed ArchIE segment calls for ESN or GWD (**uncertain** if hosted elsewhere). The ArchIE software itself is public at `https://github.com/sriramlab/ArchIE` if you need to regenerate them.

**(2) 2021–2026 papers reusing, re-plotting, or redistributing the YRI/MSL maps**
- **Uncertain.** Later studies re-evaluated the African ghost-introgression hypothesis (e.g., Ragsdale et al., 2023, *Nature*, "A weakly structured stem for human origins in Africa"; Cousins et al., 2025, *Nature Genetics*), but without live literature/repository search I cannot confirm which 2021–2026 papers directly reused, re-plotted, or redistributed the YRI/MSL map files or verify their exact Zenodo/Figshare/Dryad/GitHub URLs.

**(3) Other open precomputed archaic-segment calls for 1000 Genomes African populations**
- **Other ArchIE calls:** None known publicly for 1000G African populations beyond the Durvasula & Sankararaman (2020) release (**uncertain**).
- **IBDmix Neanderthal calls (Chen et al., 2020, *Cell*):** Because outgroup-based methods (Sprime, S\*, standard hmmix) typically use African populations as unadmixed outgroups, **IBDmix** is the main precomputed callset covering 1000G African populations (ESN, GWD, LWK, MSL, YRI)—note that these are *Neanderthal*, not ghost-archaic, calls. Software: `https://github.com/PrincetonUniversity/IBDmix`. Exact archive URL for the precomputed 1000G callsets (released via Princeton DataSpace / paper supplements) is **uncertain**.
- **Li et al. (2024, *Science*):** Also applied IBDmix across 1000G populations including African groups; exact repository URL for precomputed segment calls is **uncertain**.
- **Other ghost-archaic segment calls:** **ARGweaver-D** (Hubisz, Williams & Siepel, 2020, *PLOS Genetics*) inferred archaic/ghost segments in African genomes, but only for a small number of individuals rather than full 1000G populations; exact data URL is **uncertain**.


## Verification
- github.com/sriramlab/afr_archaic_maps: REAL (YRI+MSL only; matches what we downloaded).
- sriramlab/ArchIE: REAL, code only, no license, no precomputed predictions.
- PrincetonUniversity/IBDmix: REAL, GPL-3.0; repo holds IBDmix_calls_using_3_archaics.tar.gz (40 MB) = Neanderthal/Denisovan-type calls, not ghost calls. Not downloaded.
- No ESN/GWD ArchIE calls found anywhere (neon said none known; our searches agree).
- Neon gave no reuse-paper URLs (said uncertain). Li 2024 Science and ARGweaver-D claims not checked in depth; no data URLs given.
