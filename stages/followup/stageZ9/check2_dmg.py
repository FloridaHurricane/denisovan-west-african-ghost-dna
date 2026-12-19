import json, pysam
d_sites = json.load(open("/workspace/ghost-dna/followup/stageZ1/results/D_sites_hg19_hg38.json"))
SITE_MAP = {int(s["hg19"]): (s["Dallele"].upper(), s["other"].upper()) for s in d_sites}
out = []
for sid, url in [
    ("ShumLaka_I10872", "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720086/I10872_new_all.1240k.bam"),
    ("Kisese_I8821", "https://ftp.sra.ebi.ac.uk/vol1/run/ERR772/ERR7720083/I8821.1240k.bam"),
    ("Skog_I9133", "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2122255/I9133.SG.bam"),
    ("Champagne_cha001", "https://ftp.sra.ebi.ac.uk/vol1/run/ERR212/ERR2126379/cha001-dr_90perc_libr_160426.merge.hs37d5.fa.bam"),
]:
    bai = f"/workspace/ghost-dna/followup/stageZ9/scratch/bai/{sid}.bam.bai"
    bam = pysam.AlignmentFile(url, "rb", index_filename=bai)
    contig = "10" if "10" in bam.references else "chr10"
    safe_d = safe_o = dmg_d = dmg_o = 0
    safe_sites = set(); dmg_sites = set()
    for read in bam.fetch(contig, 66424200, 66458900):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_qcfail or read.mapping_quality < 20: continue
        seq = read.query_sequence; quals = read.query_qualities
        if seq is None or quals is None: continue
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            p1 = rpos + 1
            if p1 in SITE_MAP and quals[qpos] >= 20:
                b = seq[qpos].upper()
                d_al, o_al = SITE_MAP[p1]
                fakeable = (o_al == "C" and d_al == "T") or (o_al == "G" and d_al == "A")
                if fakeable:
                    if b == d_al: dmg_d += 1; dmg_sites.add(p1)
                    elif b == o_al: dmg_o += 1
                else:
                    if b == d_al: safe_d += 1; safe_sites.add(p1)
                    elif b == o_al: safe_o += 1
    bam.close()
    row = {"id": sid, "damage_proof_D": safe_d, "damage_proof_Ord": safe_o, "damage_proof_D_sites": len(safe_sites),
           "damage_proof_frac": round(100*safe_d/max(1,safe_d+safe_o), 1),
           "damage_prone_D": dmg_d, "damage_prone_Ord": dmg_o, "damage_prone_frac": round(100*dmg_d/max(1,dmg_d+dmg_o), 1)}
    out.append(row)
    print(f"{sid:18s} | DAMAGE-PROOF: D={safe_d:3d} Ord={safe_o:3d} ({row['damage_proof_frac']:5.1f}%, {len(safe_sites)} sites w/ D) | Damage-prone: D={dmg_d:3d} Ord={dmg_o:3d} ({row['damage_prone_frac']:5.1f}%)", flush=True)
json.dump(out, open("/workspace/ghost-dna/followup/stageZ9/results/check2_damage_proof.json", "w"), indent=2)
