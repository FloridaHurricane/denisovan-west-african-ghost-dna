#!/usr/bin/env python3
"""GD-77 step 4: summary_ancient_africa_34.json. UNTESTED HYPOTHESIS WORK."""
import csv, json, os, collections
O = os.path.dirname(os.path.abspath(__file__)) + "/"
rows = list(csv.DictReader(open(O + "ancient_africa_34_matrix.tsv"), delimiter="\t"))
logged = sum(int(l.split("\t")[0]) for l in open(O + "bytes_downloaded.log") if l.strip() and "estimate" not in l and "pysam_index_cache" not in l)
pysam_idx = 25955000   # indexes htslib/pysam cached in this folder during remote open tests
proxy_abort = 157200000        # aborted proxy attempt: server sent whole-file responses before the proxy was stopped
samples = {}
for s in ["BallitoBayA", "Mota_I5950", "ShumLaka_I10872"]:
    rr = [r for r in rows if r["sample"] == s]
    g = lambda c: [r["stretch"] for r in rr if r["call"] == c]
    samples[s] = dict(label=rr[0]["sample_label"], place=rr[0]["place"], age=rr[0]["age"], data_type=rr[0]["data_type"],
        present_high_confidence=g("Present (high-confidence)"), partial_heterozygous=g("Partial/Heterozygous"),
        absent_ordinary=len(g("Absent (ordinary)")), too_low_coverage=g("Too low coverage"),
        n_present_or_partial=len(g("Present (high-confidence)")) + len(g("Partial/Heterozygous")),
        stretches_called_on_damage_safe_transversions=sum(1 for r in rr if r["call_basis"].startswith("transv")),
        calls_that_change_if_damage_prone_sites_included=[dict(stretch=r["stretch"], damage_safe_call=r["call"], all_sites_call=r["call_using_all_sites"]) for r in rr if r["damage_sensitive_flag"] == "yes"],
        median_covered_diagnostic_sites=sorted(int(r["covered_diag_sites"]) for r in rr)[17],
        spotlight={r["stretch"]: dict(call=r["call"], deep_fraction_tv=r["deep_read_fraction_tv"], deep_reads_tv="%s/%d" % (r["deep_reads_tv"], int(r["deep_reads_tv"]) + int(r["ordinary_reads_tv"])),
                                      deep_fraction_all=r["deep_read_fraction_all"], deep_reads_all="%s/%d" % (r["deep_reads_all"], int(r["deep_reads_all"]) + int(r["ordinary_reads_all"])),
                                      covered_sites=r["covered_diag_sites"], covered_tv_sites=r["covered_tv_sites"], highlight=r["highlight"])
                   for r in rr if r["highlight"]})
out = dict(
    status="UNTESTED HYPOTHESIS. Older open ancient African skeletons checked at the 34 Denisovan-looking African stretches.",
    diagnostic_panel="2,595 diagnostic sites (804 transversions) across the 34 stretches, reused from ../denisovan_origin/scratch/step34/core_*.npz (sites where African deep copies differ strongly from ordinary African copies). Panel: diagnostic_panel_34.tsv.",
    method="Reads streamed by HTTP byte-range requests from indexed ENA BAMs (hg19/hs37d5), only the 34 windows. Reads kept: MAPQ>=30, baseQ>=30, no duplicates/secondary/supplementary/QC-fail (identical to the earlier Ballito Bay baseline; re-derived Ballito counts matched the cached ones exactly at all 13 windows re-fetched). Deep-copy share = deep-copy reads / (deep + ordinary reads). Call uses transversion sites when >=5 are covered; otherwise all sites (flagged with *). Present >=0.80, partial 0.25-0.80, absent <0.25, too low <5 covered diagnostic sites. Note: the earlier Ballito summary counted share >=0.35 as 'present', so its 6 present + 3 partial = these 2 present (both copies) + 5 partial (one copy).",
    samples_scored=samples,
    not_scored={
        "Taforalt (~15,000 BP, Morocco)": "Not scored. The open Taforalt data are unaligned 1240k capture FASTQ (SRA PRJNA422662, van de Loosdrecht 2018) or archaic-admixture capture BAMs (PRJEB84057). AADR v66 1240K genotypes were tried instead, but only 120 of the 2,595 diagnostic sites are on the 1240K panel (21 transversions; Block D has 2, chr13 has 6), and AADR pseudo-haploid codes at those sites agreed with the read-level data for Ballito Bay A and Mota only ~60-70% of the time, so they were not trusted.",
        "Shum Laka I10871 (~7,900 BP), I10873 and I10874 (~3,100 BP), Kisese II I8821 (~7,100 BP, Tanzania)": "Indexed BAMs located and indexes downloaded, but slices not fetched: the remaining download budget was used up (see downloads).",
        "South African (Eland Cave, Newcastle, Faraoskop, St Helena Bay) and Moroccan shotgun genomes (Ifri Ouberrid, Skhirat)": "Indexes downloaded early on, but not sliced, per instruction to stop after the core skeletons and because of the download budget."},
    downloads_MB=dict(logged_range_and_file_downloads=round(logged / 1e6, 2), pysam_cached_indexes_not_in_log=round(pysam_idx / 1e6, 2),
                      aborted_proxy_whole_file_transfer_estimate=round(proxy_abort / 1e6, 2),
                      total_estimate=round((logged + pysam_idx + proxy_abort) / 1e6, 2), cap=500,
                      note="Logged total includes ~54 MB of indexes for optional samples never sliced, ~39 MB re-fetching Ballito Bay slices before switching to the cached counts, and ~79 MB for the AADR 1240K .snp/.ind files used for the Taforalt attempt."),
    sources=[
        "Schlebusch et al. 2017 Science 358:652, doi:10.1126/science.aao6266; ENA PRJEB22660 (Ballito Bay A, ERR2126376)",
        "Llorente et al. 2015 Science 350:820, doi:10.1126/science.aad2879 (Mota); Lipson et al. 2022 Nature 603:290, doi:10.1038/s41586-022-04430-9; ENA PRJEB49291 (Mota I5950 WGS ERR7720082; Shum Laka ERR7720085-88; Kisese II ERR7720083)",
        "Lipson et al. 2020 Nature 577:665, doi:10.1038/s41586-020-1929-1 (Shum Laka)",
        "van de Loosdrecht et al. 2018 Science 360:548, doi:10.1126/science.aar8380 (Taforalt; SRA PRJNA422662)",
        "Allen Ancient DNA Resource v66.p1, Harvard Dataverse doi:10.7910/DVN/FFIDCW (Mallick et al. 2024 Sci Data 11:182)",
        "Diagnostic sites and Ballito Bay baseline: /workspace/ghost-dna/catalog/denisovan_origin/ (denisovan_origin_step3_step4.tsv)"],
    limits=["One person carries at most two copies, and the deep copy is only ~10% of modern African copies at these stretches, so 'absent' in one skeleton is weak evidence that the stretch was missing from that population.",
            "Shum Laka I10872 is 1240k capture: median 17 of the diagnostic sites covered per stretch, and 18 stretches had <5 damage-safe sites.",
            "Capture data can be affected by reference bias; damage-safe transversion sites are the primary call."])
json.dump(out, open(O + "summary_ancient_africa_34.json", "w"), indent=1)
print(json.dumps(out["downloads_MB"], indent=1))
for s, v in samples.items(): print(s, v["present_high_confidence"], v["partial_heterozygous"], v["too_low_coverage"])
