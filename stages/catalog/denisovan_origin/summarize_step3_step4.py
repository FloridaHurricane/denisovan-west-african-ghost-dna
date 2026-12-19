#!/usr/bin/env python3
"""GD-63 aggregate summary for Test #3 and Test #4. UNTESTED HYPOTHESIS WORK."""
import csv, json, collections, numpy as np
O = "/workspace/ghost-dna/catalog/denisovan_origin/"
rows = list(csv.DictReader(open(O + "denisovan_origin_step3_step4.tsv"), delimiter="\t"))
f = lambda r, k: float(r[k]) if r[k] not in ("", None) else float("nan")
P1 = [r for r in rows if r["test1_path1_clue"] == "True"]
BD = [r for r in rows if r["is_chr10_blockD"] == "True"][0]
def nea_cat(r):
    return r["neanderthal_summary"]
def sub(rs):
    return dict(
        n=len(rs),
        neanderthal=dict(collections.Counter(nea_cat(r) for r in rs)),
        absent_in_all_3_neanderthals=sum(r["neanderthal_summary"] == "absent in all 3" for r in rs),
        present_in_any_neanderthal=sum(int(r["n_neanderthals_present"]) > 0 for r in rs),
        partial_in_any_neanderthal=sum(int(r["n_neanderthals_partial"]) > 0 for r in rs),
        ballito=dict(collections.Counter(r["ballito_status"] for r in rs)),
        ballito_present=sum(r["ballito_status"].startswith("present") for r in rs),
        test4=dict(collections.Counter(r["test4_class"].split(";")[0] for r in rs)),
        oceanian_carriers_ge2=sum(int(r["carriers_OCN"]) >= 2 for r in rs),
    )
def detail(r):
    keys = ["stretch", "step1_clue", "den_match_blk", "vin_match_blk", "altnea_match_blk", "chag_match_blk", "neanderthal_summary",
            "vin_d_blk_per_site", "vin_d_ord_per_site", "altnea_d_blk_per_site", "altnea_d_ord_per_site", "chag_d_blk_per_site", "chag_d_ord_per_site",
            "ballito_blk_read_frac", "ballito_blk_read_frac_tv", "ballito_status", "freq_deep_all_african"] + \
           ["freq_deep_%s" % s for s in ("YRI", "ESN", "GWD", "MSL", "LWK", "San", "Mbuti", "Biaka")] + \
           ["carriers_OCN", "n_haps_OCN", "carriers_EAS", "carriers_SAS", "carriers_EUR", "carriers_MID", "carriers_Mozabite_NAfrica", "carriers_OCN_match_to_altai_den",
            "carrier_pops_OCN", "carrier_pops_SAS", "trace_ocn_DEN_haps", "trace_eas_DEN_haps", "trace_sas_DEN_haps", "test4_class"]
    return {k: r[k] for k in keys}
by = collections.Counter()
log = [l.split("\t") for l in open(O + "bytes_step3_step4.log") if l.strip()]
tot = sum(int(l[0]) for l in log)
def part(pred): return sum(int(l[0]) for l in log if pred(l[1] if len(l) > 1 else "ballito"))
bytes = dict(total_MB=round(tot / 1e6, 1),
    index_files_MB=round(part(lambda t: t.startswith("index")) / 1e6, 1),
    vindija_and_altai_neanderthal_vcf_MB=round(part(lambda t: t.startswith("vin_core") or t.startswith("altnea_core")) / 1e6, 1),
    chagyrskaya_bam_MB=round(part(lambda t: t.startswith("chag")) / 1e6, 1),
    ballito_bam_and_index_MB=round(part(lambda t: t == "ballito") / 1e6, 1),
    debug_reads_MB=round(part(lambda t: t.startswith("debug")) / 1e6, 1),
    note="Includes ~4 MB of failed Chagyrskaya plain-gzip VCF attempts and ~1.6 MB of debug re-reads. Modern-genome data (gnomAD HGDP+1KG) and Altai Denisovan came from windows already on disk (0 new bytes).")
hg_any = sum(any(f(r, "freq_deep_%s" % s) > 0 for s in ("San", "Mbuti", "Biaka")) for r in rows)
subs_all = sum(all(f(r, "freq_deep_%s" % s) > 0 for s in ("YRI", "ESN", "GWD", "MSL", "LWK")) for r in rows)
S = {
 "status": "UNTESTED HYPOTHESIS. GD-63 Test #3 (Neanderthals + ancient African) and Test #4 (Northern vs Southern Denisovan) on the 34 Denisovan-looking African stretches.",
 "methods": {
  "sites": "Test #1 diagnostic sites in each core window: sites where the African deep copies ('blk') and ordinary African copies ('ord') differ strongly (>=65% vs <=15%), with an ape-based ancestral letter known. Diagnostic-site counts reproduce Test #1 exactly for all 34.",
  "groups": "African deep vs ordinary copies defined exactly as in Test #1 (same haplotype counts for all 34).",
  "match": "match_blk = share of letters at diagnostic sites equal to the African deep-copy letter (allele average for diploid archaic calls; read share for BAM pileups). Status: present >= 0.65, partial 0.35-0.65, absent < 0.35.",
  "divergence": "d_blk_per_site = 1 - match_blk; d_ord_per_site = 1 - match_ord, at diagnostic sites only.",
  "neanderthals": "Vindija 33.19 and Altai Neanderthal: all-sites snpAD VCFs (hg19, MPI-EVA), tabix-streamed. Chagyrskaya 8: the MPI-EVA VCF is plain gzip (not sliceable), so reads were streamed from the indexed chrN.rh.bam (MAPQ>=25, baseQ>=30).",
  "ballito": "Ballito Bay A (~2,000-year-old South African hunter-gatherer), ENA ERR2126376 BAM, streamed reads (MAPQ>=30, baseQ>=30). Status uses transversion-only diagnostic sites to avoid ancient-DNA damage (falls back to all sites if none). Present if deep-copy letter share >= 0.35; 0.15-0.35 partly/unclear; < 0.15 not seen. One person has only two copies, and the deep copy is only ~10% of African copies, so 'not seen' in one person is weak evidence of absence.",
  "other_ancient_africans": "Mota and Shum Laka were not checked: no small sliceable ancient-African genotype file for these 34 windows is on disk, and the Allen Ancient DNA Resource slice already on disk covers only chr10 Block D. Not downloaded (would be large).",
  "modern_carriers": "A modern haplotype carries the deep copy if it matches the African deep-copy letter at >= 70% of diagnostic sites and matches it more than the ordinary letter. Groups: Oceanians = 28 HGDP Papuan + Bougainville (56 haplotypes); East/South Asian/European = HGDP + 1000 Genomes; Middle Eastern = HGDP Bedouin, Druze, Palestinian (Mozabite counted separately as North African); Americans = 1000 Genomes AMR (often carry African ancestry).",
  "test4_classes": "A non-African group counts as carrying the deep copy if >= 2 haplotypes carry it. No Southern Denisovan genome exists, so Oceanian carriers stand in for DNA from Southern Denisovans; their match to the Altai Denisovan is reported. Caveat: not seeing a stretch in Oceanians is weaker evidence than seeing it, because DNA from Southern Denisovans is only a few percent of a Papuan genome.",
  "trace_crosscheck": "trace_*_DEN_haps columns = haplotypes TRACE (Zhang et al. 2026) labels Denisovan-like and covering >=50% of the stretch, from /workspace/ghost-dna/trace-zenodo/results/catalog203_trace_overlap.tsv.",
 },
 "all_34": sub(rows),
 "test1_path1_clue_8": sub(P1),
 "african_spread": {
  "stretches_with_deep_copy_in_all_5_west_east_african_subgroups_YRI_ESN_GWD_MSL_LWK": subs_all,
  "stretches_with_deep_copy_in_at_least_one_hunter_gatherer_group_San_Mbuti_Biaka": hg_any,
  "path1_clue_stretches_with_deep_copy_in_at_least_one_hunter_gatherer_group": sum(any(f(r, "freq_deep_%s" % s) > 0 for s in ("San", "Mbuti", "Biaka")) for r in P1),
 },
 "median_match_blk": {k: round(float(np.nanmedian([f(r, k + "_match_blk") for r in rows])), 3) for k in ("den", "vin", "altnea", "chag")},
 "chr10_blockD": detail(BD),
 "path1_clue_8_detail": [detail(r) for r in P1],
 "oceanian_carrier_stretches": [dict(stretch=r["stretch"], carriers_OCN=r["carriers_OCN"], pops=r["carrier_pops_OCN"], match_to_altai_den=r["carriers_OCN_match_to_altai_den"], den_match_blk=r["den_match_blk"], neanderthals=r["neanderthal_summary"], path1_clue=r["test1_path1_clue"]) for r in rows if int(r["carriers_OCN"]) >= 1],
 "ballito_present_stretches": [r["stretch"] for r in rows if r["ballito_status"].startswith("present")],
 "neanderthal_partial_stretches": [dict(stretch=r["stretch"], vin=r["vin_match_blk"], altnea=r["altnea_match_blk"], chag=r["chag_match_blk"]) for r in rows if int(r["n_neanderthals_partial"]) > 0],
 "downloads": bytes,
 "sources": [
  "gnomAD HGDP+1KG phased haplotypes v2 (GRCh38): Koenig et al. 2024; HGDP Bergstrom et al. 2020; 1000 Genomes",
  "Altai Denisovan, Vindija 33.19, Altai Neanderthal VCFs: MPI-EVA https://cdna.eva.mpg.de/neandertal/Vindija/VCF/ (Meyer et al. 2012; Prufer et al. 2014, 2017)",
  "Chagyrskaya 8 BAM: MPI-EVA https://cdna.eva.mpg.de/neandertal/Chagyrskaya/BAM/ (Mafessoni et al. 2020)",
  "Ballito Bay A BAM: ENA ERR2126376 (Schlebusch et al. 2017 Science)",
  "TRACE Zenodo tables (Zhang et al. 2026 Science 393:eaef8874, Zenodo 10.5281/zenodo.19685110)"
 ],
}
json.dump(S, open(O + "summary_step3_step4.json", "w"), indent=1)
print(json.dumps({k: S[k] for k in ("all_34", "test1_path1_clue_8", "african_spread", "median_match_blk", "ballito_present_stretches", "neanderthal_partial_stretches", "downloads")}, indent=1))
for o in S["oceanian_carrier_stretches"]: print(o)
print(json.dumps(S["chr10_blockD"], indent=0))
for d in S["path1_clue_8_detail"]: print(d["stretch"], d["neanderthal_summary"], d["ballito_status"], "OCN", d["carriers_OCN"], "EAS", d["carriers_EAS"], "SAS", d["carriers_SAS"], d["test4_class"])
