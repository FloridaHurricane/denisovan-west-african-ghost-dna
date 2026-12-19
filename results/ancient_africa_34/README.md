# Older ancient African skeletons at the 34 Denisovan-looking stretches (UNTESTED HYPOTHESIS)

Scored: Ballito Bay A (~2,000 BP, South Africa; cached baseline), Mota (~4,500 BP, Ethiopia; shotgun), Shum Laka I10872 (~7,800 BP, Cameroon; 1240k capture).
Not scored: Taforalt (~15,000 BP; no indexed open shotgun BAM; AADR 1240K genotypes too sparse and not concordant with reads), Shum Laka I10871/I10873/I10874 and Kisese II (not fetched: download budget).

Re-run: `python build_panel.py`, then `python fetch_ancient_slices.py SAMPLE URL` (needs scratch/bai/SAMPLE.bai), then `python score_ancient_africa_34.py`, `python make_summary.py`, `python plot_summary.py`.
Per-site base counts: counts/. Outputs: ancient_africa_34_matrix.tsv, summary_ancient_africa_34.json, ancient_africa_34_summary.png. Download log: bytes_downloaded.log.
