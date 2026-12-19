import pickle, json
P=pickle.load(open('scratch_gd66_out.pkl','rb')); R1=json.load(open('run1_cousins_fullGC_summary.json'))
rows=P['rows']
keep=['label','genes','d_HC','ratio_chimp','ratio_bonobo','ratio_gorilla','ratio_orangutan','ape_rate_ratio','local_tv_fraction_human_chimp','deep_vs_den_diffs','deep_vs_den_sites','deep_vs_den_tv','deep_vs_den_CpG','split_all_apecal_Ma','split_noncpg_apecal_Ma','split_tv_scaled_apecal_Ma','decode_cMMb','decode_pctile_genome','pyrho_yri_cMMb','pyrho_pctile_genome','hotspot_note','deep_vs_papuan','deep_vs_ballito','ord_vs_ballito','ballito_status','n_papuan_carriers','deep_group','tree_all_deep_group_support_pct','tree_noncpg_deep_group_support_pct','tree_tv_deep_group_support_pct','deep_group_shared_branch_My','first_split_after_ape_root','tree_all_newick_Ma']
def blk(k):
    s=R1[k]['strict']; e=s['per_genome_2.8Gb_reweighted']; se=s['per_genome_se']
    return {'deep_all':e['deep_all'],'ge_all':e['ge_all'],'ge_all_se':se['ge_all'],'ge_den':e['ge_den'],'ge_den_se':se['ge_den'],'dbo':R1[k]['dbo_strict']}
out={'what':'GD-66 local-clock / DNA-shuffling check and rooted NJ family trees (200 bootstrap) for 8 Denisovan-looking stretches. UNTESTED HYPOTHESIS WORK.',
 'methods':{
  'sequences':'Core stretch, all letters where the human reference and ape ancestor are readable. African deep vs ordinary copies = same grouping as Tests #1/#3. Papuan deep copy = consensus of Oceanian haplotypes passing the Test #4 carrier rule. Altai Denisovan, Vindija, Altai Neanderthal = allele closer to the African deep copy where heterozygous (Neanderthals GQ>=20). Chagyrskaya and Ballito Bay = majority letter from reads (depth>=4, >=70% one letter) at the modern-variable sites stored earlier; other sites filled with the human reference (assumption).',
  'outgroup':'Great-ape ancestral sequence (chimp agreeing with gorilla or orangutan, else gorilla=orangutan), same rule as the ape check.',
  'trees':'Neighbour-joining on p-distances with pairwise deletion; rooted on the ape-ancestor branch; 200 bootstrap resamples of sites. Sensitivity: non-CpG sites only, transversion-only distances.',
  'branch_lengths':'pairwise differences per letter x 1000 / local ape (gorilla+orangutan) rate ratio = millions of years',
  'clock':'ape ratios and split times from ape_check_34.tsv and denisovan_origin_34.tsv; human-chimp transversion share across the 34 stretches: median 0.327',
  'recombination':'deCODE 2019 average map (hg38) and pyrho YRI map; percentile = share of same-length windows across chr1-22 with lower mean rate; cut-here spot = deCODE >=10 cM/Mb averaged over 1 kb'},
 'loci':{r['locus']:{k:r.get(k) for k in keep} for r in rows},
 'chr3_143410000_left20kb_sensitivity':P['chr3_left'],
 'chr13_note':'African deep copy vs Altai Denisovan: 3 differing letters out of 16,873 readable letters; all 3 transversions; at all 3 the deep copy, ordinary copy and ape ancestor agree, so the differences sit on the Denisovan side. African deep copy vs Ballito Bay: 0 differences. Papuan deep copy vs African deep copy: 5 differences, all C>A / G>T type.',
 'limitations':['Ballito Bay and Chagyrskaya were stored only at modern-variable sites; other sites assumed to be the reference letter.',
   'chr6:94378000 Ballito Bay is only a partial match (57% deep-copy letters) with many C/T-type differences (possible ancient-DNA damage); it falls outside all groups.',
   'chr3:143410000: the Altai Denisovan matches the deep copy only over the left ~20 kb; the right ~14 kb differs from both African copies, inflating its branch in the whole-stretch tree.',
   'chr6:127044000: Vindija and Altai Neanderthal branch off first; deep-group support only 66% (96% transversions only).',
   'Consensus sequences hide variation within each group; trees are descriptive, not a formal test of mixing.'],
 'GD59_run1_cousins2025_fullGC':{'status':'finished (run_all.log: 600 reps, done 15380s, RUN1DONE)',
   'note':'pyrho_yri map, strict+archaic mask, sim block rule, per genome 2.8 Gb. Real African baseline on this same scoring: >=34.15 clusters 530.7 per genome, p99 35.91 (followup6/baseline/summ.log). The 539.9 figure quoted in the brief is from the decode2019-map Cousins run (followup5/summary5_run.log); 13.0 Den matches the unmasked pyrho Cousins run (ge_den 13.05).',
   'fullGC':blk('cousins_fullGC'),'noGC_same_scoring':blk('cousins_noGC')}}
json.dump(out,open('summary_trees_and_clock.json','w'),indent=1)
print(json.dumps(out['GD59_run1_cousins2025_fullGC'],indent=1))
