#!/usr/bin/env python3
"""GD-71: super-archaic overlap + inversion / segmental-dup / gene skeptic checks on the 34 Denisovan-looking African stretches.
UNTESTED HYPOTHESIS work. Single-threaded, local Python only."""
import csv, gzip, json, re, os
import numpy as np, pandas as pd
csv.field_size_limit(1 << 30)
G = '/workspace/ghost-dna'
OUT = f'{G}/catalog/superarchaic_overlap'
REF = f'{OUT}/ref'
TZ = f'{G}/trace-zenodo'
CH = [f'chr{i}' for i in range(1, 23)]

# ---------- catalog ----------
cat = {r['id']: r for r in csv.DictReader(open(f'{TZ}/catalog203.tsv'), delimiter='\t')}
d34 = list(csv.DictReader(open(f'{G}/catalog/denisovan_origin/denisovan_origin_34.tsv'), delimiter='\t'))
s34 = list(csv.DictReader(open(f'{G}/catalog/denisovan_origin/denisovan_origin_step3_step4.tsv'), delimiter='\t'))
s34 = {r['id']: r for r in s34}
rows = []
for x in d34:
    c = cat[x['id']]
    assert c['cat'] == 'Denisovan-looking'
    rows.append(dict(id=x['id'], chrom='chr'+str(c['ch']), hg19_start=int(c['pos0']), hg19_end=int(c['pos1']),
                     hg38_start=int(c['b38']), hg38_end=int(c['e38']),
                     is_blockD_window=x['is_chr10_blockD'] == 'True',
                     papuan_shared=s34[x['id']]['test4_class'].startswith('Northern + Southern'),
                     ocn_carriers=s34[x['id']]['carriers_OCN'],
                     neanderthal=s34[x['id']]['neanderthal_summary'], ballito=s34[x['id']]['ballito_status']))
assert len(rows) == 34
S = pd.DataFrame(rows)
# 203-stretch catalog for context
C203 = pd.DataFrame([dict(id=r['id'], cat=r['cat'], chrom='chr'+str(r['ch']), hg38_start=int(r['b38']), hg38_end=int(r['e38'])) for r in cat.values()])

# ---------- TRACE super-archaic calls (hg38) ----------
def load_super(k):
    d = pd.read_csv(f'{TZ}/slim/{k}.slim.tsv.gz', sep='\t')
    s = d[d.assign_label == 'SUPER']
    return s
sup_den = load_super('t31500_den')
sup_nea = load_super('t31500_nea')
ocn = pd.read_csv(f'{TZ}/slim/ocn.slim.tsv.gz', sep='\t')
ocn_den = ocn[ocn.assign_label == 'DEN']

def merge(iv):
    iv = sorted(iv); out = []
    for a, b in iv:
        if out and a <= out[-1][1]: out[-1][1] = max(out[-1][1], b)
        else: out.append([a, b])
    return out

def by_chrom(df, sc='start', ec='end', cc='chrom'):
    return {c: merge([(int(a), int(b)) for a, b in zip(g[sc], g[ec])]) for c, g in df.groupby(cc)}

U_den = by_chrom(sup_den); U_nea = by_chrom(sup_nea)
sup_all = pd.concat([sup_den, sup_nea]); U_sup = by_chrom(sup_all)
U_ocnden = by_chrom(ocn_den)

def ov_bp(c, s, e, U):
    return sum(max(0, min(e, b) - max(s, a)) for a, b in U.get(c, []))
def dist_to(c, s, e, U):
    best = None
    for a, b in U.get(c, []):
        d = 0 if (a < e and s < b) else (a - e if a >= e else s - b)
        best = d if best is None else min(best, d)
    return best
def haps_overlap(c, s, e, df):
    g = df[(df.chrom == c) & (df.start < e) & (df.end > s)]
    return int(g.ID.nunique())

# ---------- callable genome (hg38, 1 kb bins; same definition as earlier TRACE overlap null) ----------
CS = dict((l.split()[0], int(l.split()[1])) for l in open(f'{TZ}/extracted/trace_zenodo/data/metadata/hg38.chrom.sizes'))
excl = pd.read_csv(f'{TZ}/extracted/trace_zenodo/data/metadata/centromeres_grch38.singer_exclude_regions.bed', sep='\t', header=None)
call = {}
for c in CH:
    nb = CS[c] // 1000 + 2
    m = np.ones(nb, bool)
    for _, r in excl[excl[0] == c].iterrows(): m[int(r[1]) // 1000:int(np.ceil(r[2] / 1000))] = False
    call[c] = m
callable_bp = int(sum(call[c].sum() for c in CH)) * 1000

def bins_of(U):
    B = {}
    for c in CH:
        a = np.zeros(len(call[c]), bool)
        for s, e in U.get(c, []): a[int(s // 1000):int(np.ceil(e / 1000))] = True
        B[c] = a
    return B

def perm(stretches, U, NS=2000, seed=20261218, near=0):
    """circular shift of each stretch within its chromosome; returns observed + null for count of stretches overlapping (or within `near` bp)."""
    B = bins_of(U)
    if near:
        for c in CH:
            k = near // 1000
            a = B[c].copy()
            for j in range(1, k + 1):
                a[:-j] |= B[c][j:]; a[j:] |= B[c][:-j]
            B[c] = a
    rng = np.random.default_rng(seed)
    obs = 0; nullc = np.zeros(NS); obsbp = 0.0; nullbp = np.zeros(NS); tot = 0
    shifts = {c: rng.integers(1000, int(call[c].sum()) - 1000, NS) for c in set(stretches.chrom)}
    for _, r in stretches.iterrows():
        c = r.chrom; b0, b1 = int(r.hg38_start // 1000), int(np.ceil(r.hg38_end / 1000))
        n = len(B[c]); tot += r.hg38_end - r.hg38_start
        obs += B[c][b0:b1].any(); obsbp += B[c][b0:b1].sum() * 1000
        for i in range(NS):
            idx = (np.arange(b0, b1) + shifts[c][i]) % n
            nullc[i] += B[c][idx].any(); nullbp[i] += B[c][idx].sum() * 1000
    return dict(observed_stretches=int(obs), null_mean_stretches=round(float(nullc.mean()), 3),
                null_95pct=[float(np.percentile(nullc, 2.5)), float(np.percentile(nullc, 97.5))],
                p_enrichment=round(float((1 + (nullc >= obs).sum()) / (NS + 1)), 4),
                p_depletion=round(float((1 + (nullc <= obs).sum()) / (NS + 1)), 4),
                observed_bp_overlap_fraction=round(obsbp / tot, 4), null_mean_bp_overlap_fraction=round(float(nullbp.mean() / tot), 4),
                p_enrichment_bp=round(float((1 + (nullbp >= obsbp).sum()) / (NS + 1)), 4),
                n_shifts=NS, near_bp=near)

res = {'status': 'UNTESTED HYPOTHESIS. GD-71 super-archaic overlap and skeptic checks (inversions, segmental duplications, genes) on the 34 Denisovan-looking African stretches.'}

# per-stretch TRACE columns
for i, r in S.iterrows():
    c, s, e = r.chrom, r.hg38_start, r.hg38_end
    S.loc[i, 'trace_SUPER_den_bp'] = ov_bp(c, s, e, U_den)
    S.loc[i, 'trace_SUPER_nea_bp'] = ov_bp(c, s, e, U_nea)
    S.loc[i, 'trace_SUPER_any_bp'] = ov_bp(c, s, e, U_sup)
    S.loc[i, 'trace_SUPER_haps_overlap'] = haps_overlap(c, s, e, sup_all)
    d = dist_to(c, s, e, U_sup); S.loc[i, 'trace_SUPER_nearest_bp_same_chrom'] = -1 if d is None else d
    S.loc[i, 'trace_OCN_DEN_haps_overlap'] = haps_overlap(c, s, e, ocn_den)
    S.loc[i, 'trace_OCN_DEN_bp'] = ov_bp(c, s, e, U_ocnden)
# Block D exact
BD = dict(chrom='chr10', hg19=(66424408, 66458668), hg38=(64664651, 64698911))
bd_trace = dict(exact_hg19=f"chr10:{BD['hg19'][0]}-{BD['hg19'][1]}", exact_hg38=f"chr10:{BD['hg38'][0]}-{BD['hg38'][1]}",
                super_bp=ov_bp('chr10', *BD['hg38'], U_sup), nearest_super_bp=dist_to('chr10', *BD['hg38'], U_sup),
                ocn_den_haps=haps_overlap('chr10', *BD['hg38'], ocn_den))

def union_bp(U):
    return int(sum(b - a for c in U for a, b in U[c]))
trace_info = dict(
    den_table='trace_t31500_den.csv.gz: "super-archaic segments within Denisovan segments in Oceanians" (README); SUPER rows',
    nea_table='trace_t31500_nea.csv.gz (slim copy on disk): SUPER rows; README does not describe this table separately, treated as a secondary set',
    SUPER_den_rows=int(len(sup_den)), SUPER_den_haplotypes=int(sup_den.ID.nunique()), SUPER_den_union_bp=union_bp(U_den),
    SUPER_nea_rows=int(len(sup_nea)), SUPER_nea_haplotypes=int(sup_nea.ID.nunique()), SUPER_nea_union_bp=union_bp(U_nea),
    SUPER_combined_union_bp=union_bp(U_sup), SUPER_combined_union_regions=int(sum(len(U_sup[c]) for c in U_sup)),
    OCN_DEN_rows=int(len(ocn_den)), OCN_DEN_haplotypes_total=int(ocn.ID.nunique()),
    genome_build='hg38 (TRACE archive); catalog hg38 coordinates used',
    callable_definition='hg38 1-kb bins outside centromeres_grch38.singer_exclude_regions.bed (same as earlier TRACE overlap null)',
    callable_bp=callable_bp,
    peak_file_note='archive listing shows data/peaks/results/enrichments/SuperArchaic/bed/SUPER.hg38.bed (4,170 bytes, enrichment peaks); not extracted when the archive was unpacked and the tarball was deleted, so not used. Per-haplotype SUPER calls were used instead.')
perm_sets = {'SUPER_combined_any_overlap': (U_sup, 0), 'SUPER_combined_within_50kb': (U_sup, 50000),
             'SUPER_den_any_overlap': (U_den, 0), 'OCN_DEN_any_overlap': (U_ocnden, 0)}
pap = S[S.papuan_shared]
perms = {}
for name, (U, near) in perm_sets.items():
    perms[name] = {'all_34': perm(S, U, near=near),
                   'papuan_shared_7': perm(pap, U, near=near),
                   'catalog203_context': perm(C203, U, near=near)}
    for cc in ['Denisovan-looking', 'neither']:
        pass
res['trace_super_archaic'] = dict(info=trace_info, permutations=perms, blockD_exact=bd_trace,
    counts=dict(
        all34_overlap_SUPER=int((S.trace_SUPER_any_bp > 0).sum()),
        papuan7_overlap_SUPER=int(((S.trace_SUPER_any_bp > 0) & S.papuan_shared).sum()),
        all34_within_50kb_SUPER=int(((S.trace_SUPER_nearest_bp_same_chrom >= 0) & (S.trace_SUPER_nearest_bp_same_chrom <= 50000)).sum()),
        all34_overlap_OCN_DEN=int((S.trace_OCN_DEN_bp > 0).sum()),
        papuan7_overlap_OCN_DEN=int(((S.trace_OCN_DEN_bp > 0) & S.papuan_shared).sum()),
        chr13_105866000=S[S.id.str.contains('chr13_105866000')][['trace_SUPER_any_bp', 'trace_SUPER_nearest_bp_same_chrom', 'trace_OCN_DEN_haps_overlap']].to_dict('records'),
        blockD_window=S[S.is_blockD_window][['trace_SUPER_any_bp', 'trace_SUPER_nearest_bp_same_chrom', 'trace_OCN_DEN_haps_overlap']].to_dict('records')))

# ---------- Hubisz 2020 partial lists (hg19) from PLOS S1/S2 Tables ----------
def parse_pdf_table(p):
    import subprocess
    t = subprocess.run(['pdftotext', '-layout', p, '-'], capture_output=True, text=True).stdout
    out = []
    for m in re.finditer(r'chr(\w+):(\d+)-(\d+)\s+(\d+)', t):
        out.append(dict(chrom='chr' + m.group(1), start=int(m.group(2)), end=int(m.group(3)), count=int(m.group(4))))
    return out
hub_sd = parse_pdf_table(f'{REF}/hubisz2020_S1_Table.pdf')
hub_sn = parse_pdf_table(f'{REF}/hubisz2020_S2_Table.pdf')
def lst_by_chrom(L):
    d = {}
    for r in L: d.setdefault(r['chrom'], []).append((r['start'], r['end']))
    return {c: merge(v) for c, v in d.items()}
H_sd = lst_by_chrom(hub_sd); H_sn = lst_by_chrom(hub_sn)
for i, r in S.iterrows():
    c, s, e = r.chrom, r.hg19_start, r.hg19_end
    S.loc[i, 'hubisz2020_S1_SupDen_partial_bp'] = ov_bp(c, s, e, H_sd)
    d = dist_to(c, s, e, H_sd); S.loc[i, 'hubisz2020_S1_nearest_bp'] = -1 if d is None else d
    S.loc[i, 'hubisz2020_S2_SupNea_partial_bp'] = ov_bp(c, s, e, H_sn)
res['hubisz2020'] = dict(
    full_tracts_status='NOT RETRIEVED: the Hubisz et al. 2020 full result files are hosted at http://compgen.cshl.edu/ARGweaver/introgressionHub/ which returned HTTP 403 Forbidden to this computer; the Internet Archive holds directory listings (files/M1A, files/M2B) but no snapshots of the individual .bed/.bb/.bw files. The GitHub repo CshlSiepelLab/argweaver-d-analysis holds scripts only.',
    partial_lists=dict(
        S1_Table='Sup->Den regions overlapping Den->Hum regions predicted by the CRF (hg19): a filtered SUBSET of super-archaic Denisovan regions, not the full set',
        S1_regions=len(hub_sd), S1_bp=int(sum(r["end"] - r["start"] for r in hub_sd)),
        S2_Table='Sup->Nea regions overlapping Nea->Hum regions (hg19), subset',
        S2_regions=len(hub_sn),
        all34_overlap_S1=int((S.hubisz2020_S1_SupDen_partial_bp > 0).sum()),
        all34_within_50kb_S1=int(((S.hubisz2020_S1_nearest_bp >= 0) & (S.hubisz2020_S1_nearest_bp <= 50000)).sum()),
        all34_overlap_S2=int((S.hubisz2020_S2_SupNea_partial_bp > 0).sum()),
        papuan7_overlap_S1=int(((S.hubisz2020_S1_SupDen_partial_bp > 0) & S.papuan_shared).sum()),
        note='Partial lists only; a non-overlap here does not rule out overlap with the full Hubisz super-archaic set. No permutation reported because the lists are filtered subsets.'),
    prufer2014='Not attempted separately: Prufer et al. 2014 inferred super-archaic ancestry in the Denisovan genome but the task scope prioritised Hubisz 2020 and TRACE; no Prufer super-archaic tract file was located on disk.')

# ---------- inversions (1000 Genomes phase 3 SV, hg19/GRCh37) ----------
inv = pd.read_csv(f'{REF}/kg1_phase3_inversions_hg19.bed', sep='\t')
INV = by_chrom(inv)
# ---------- segmental duplications (UCSC hg19 genomicSuperDups) ----------
sd = pd.read_csv(f'{REF}/genomicSuperDups.txt.gz', sep='\t', header=None, usecols=[1, 2, 3])
sd.columns = ['chrom', 'start', 'end']
SD = by_chrom(sd)
def near_flag(d):
    return d is not None and 0 < d <= 50000
for i, r in S.iterrows():
    c, s, e = r.chrom, r.hg19_start, r.hg19_end
    L = e - s
    S.loc[i, 'len_bp'] = L
    ob = ov_bp(c, s, e, INV); d = dist_to(c, s, e, INV)
    S.loc[i, 'inversion_overlap_bp'] = ob
    S.loc[i, 'inversion_overlap'] = 'direct' if ob > 0 else ('within_50kb' if near_flag(d) else 'none')
    S.loc[i, 'inversion_nearest_bp'] = -1 if d is None else d
    hits = inv[(inv.chrom == c) & (inv.start < e + 50000) & (inv.end > s - 50000)]
    S.loc[i, 'inversion_ids_within_50kb'] = ';'.join(hits.id.tolist())
    sb = ov_bp(c, s, e, SD); d2 = dist_to(c, s, e, SD)
    S.loc[i, 'segdup_overlap_bp'] = sb
    S.loc[i, 'segdup_overlap_frac'] = round(sb / L, 4)
    S.loc[i, 'segdup_overlap'] = 'direct' if sb > 0 else ('within_50kb' if near_flag(d2) else 'none')
    S.loc[i, 'segdup_nearest_bp'] = -1 if d2 is None else d2
# exact Block D hg19 for inversion/segdup/genes
bd19 = BD['hg19']
bd_struct = dict(inversion_overlap_bp=ov_bp('chr10', *bd19, INV), inversion_nearest_bp=dist_to('chr10', *bd19, INV),
                 segdup_overlap_bp=ov_bp('chr10', *bd19, SD), segdup_nearest_bp=dist_to('chr10', *bd19, SD))

# ---------- genes (UCSC hg19 refGene) ----------
rg = pd.read_csv(f'{REF}/refGene.txt.gz', sep='\t', header=None, usecols=[2, 3, 4, 5, 6, 7, 9, 10, 12],
                 )
rg.columns = ['chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonStarts', 'exonEnds', 'name2']
rg = rg[rg.chrom.isin(CH)]
genes = {}   # chrom -> list of (start,end,name)
exons = {}   # chrom -> merged exon intervals
cdss = {}
for c, g in rg.groupby('chrom'):
    genes[c] = sorted(zip(g.txStart.astype(int), g.txEnd.astype(int), g.name2.astype(str)))
    ex = []; cd = []
    for _, t in g.iterrows():
        es = [int(x) for x in str(t.exonStarts).strip(',').split(',') if x]
        ee = [int(x) for x in str(t.exonEnds).strip(',').split(',') if x]
        ex += list(zip(es, ee))
        if t.cdsEnd > t.cdsStart:
            for a, b in zip(es, ee):
                a2, b2 = max(a, int(t.cdsStart)), min(b, int(t.cdsEnd))
                if b2 > a2: cd.append((a2, b2))
    exons[c] = merge(ex); cdss[c] = merge(cd)
GENE = {c: merge([(a, b) for a, b, _ in v]) for c, v in genes.items()}
def genes_overlapping(c, s, e, flank=0):
    return sorted(set(n for a, b, n in genes.get(c, []) if a < e + flank and s - flank < b))
def nearest_gene(c, s, e):
    best = None
    for a, b, n in genes.get(c, []):
        d = 0 if (a < e and s < b) else (a - e if a >= e else s - b)
        if best is None or d < best[0]: best = (d, n)
    return best
IMMUNE_PREFIX = ('HLA-', 'KIR', 'LILR', 'MICA', 'MICB', 'TAP1', 'TAP2', 'ERAP', 'ABO', 'MUC7', 'IGH', 'IGK', 'IGL', 'TRA', 'TRB', 'TRG', 'TRD', 'NLRP', 'TLR', 'FCGR', 'SIGLEC', 'DEFB', 'DEFA', 'CCL', 'CCR', 'CXCL', 'CXCR', 'IL', 'CLEC', 'FUT2')
for i, r in S.iterrows():
    c, s, e = r.chrom, r.hg19_start, r.hg19_end
    L = e - s
    exb = ov_bp(c, s, e, exons); cdb = ov_bp(c, s, e, cdss); gb = ov_bp(c, s, e, GENE)
    go = genes_overlapping(c, s, e)
    if exb > 0: cls = 'exonic (coding)' if cdb > 0 else 'exonic (non-coding exon / UTR)'
    elif gb > 0: cls = 'intronic'
    else: cls = 'intergenic'
    S.loc[i, 'gene_class'] = cls
    S.loc[i, 'exon_overlap_bp'] = exb; S.loc[i, 'cds_overlap_bp'] = cdb; S.loc[i, 'gene_body_overlap_bp'] = gb
    S.loc[i, 'genes_overlapping'] = ';'.join(go)
    S.loc[i, 'genes_within_50kb'] = ';'.join(genes_overlapping(c, s, e, 50000))
    ng = nearest_gene(c, s, e); S.loc[i, 'nearest_gene'] = ng[1] if ng else ''; S.loc[i, 'nearest_gene_dist_bp'] = ng[0] if ng else -1
    flags = []
    if c == 'chr6' and s < 34000000 and e > 28000000: flags.append('MHC/HLA region (chr6:28-34 Mb)')
    imm = [n for n in genes_overlapping(c, s, e, 50000) if n.upper().startswith(IMMUNE_PREFIX) and not n.upper().startswith(('IL', 'TRA', 'TRB')) or n.upper() in ('ABO', 'MUC7', 'ERAP1', 'ERAP2', 'FUT2')]
    # tighter immune filter: require prefix match on gene symbol start with known families
    imm = sorted(set(n for n in genes_overlapping(c, s, e, 50000) if re.match(r'^(HLA-|KIR\d|KIR2|KIR3|LILR|MICA$|MICB$|TAP1$|TAP2$|ERAP\d|ABO$|MUC7$|IGH|IGK|IGL|TRAV|TRBV|TRGV|TRDV|NLRP|TLR\d|FCGR|SIGLEC|DEFB|DEFA|CCL\d|CCR\d|CXCL|CXCR|CLEC|FUT2$)', n.upper())))
    if imm: flags.append('immune-family gene within 50 kb: ' + ','.join(imm))
    S.loc[i, 'balancing_selection_or_immune_flag'] = '; '.join(flags) if flags else 'none'
bd_gene_ex = ov_bp('chr10', *bd19, exons); bd_gene_b = ov_bp('chr10', *bd19, GENE)
bd_struct['genes_overlapping'] = genes_overlapping('chr10', *bd19)
bd_struct['gene_class'] = 'exonic' if bd_gene_ex > 0 else ('intronic' if bd_gene_b > 0 else 'intergenic')
bd_struct['hubisz_S1_bp'] = ov_bp('chr10', *bd19, H_sd)

res['inversions'] = dict(
    source='1000 Genomes Project phase 3 integrated structural variant map, ALL.wgs.mergedSV.v8.20130502.svs.genotypes.vcf.gz (GRCh37/hs37d5 = hg19 coordinates), records with SVTYPE=INV (INV_delly simple + CINV_delly complex inversions), 786 inversions',
    invfest_status='InvFEST (invfestdb.uab.cat, redirected to invfestdb.researchmar.net) returned HTTP 403 to this computer; not used.',
    n_inversions=int(len(inv)), inversion_union_bp=union_bp(INV),
    all34_direct=int((S.inversion_overlap == 'direct').sum()),
    all34_within_50kb_only=int((S.inversion_overlap == 'within_50kb').sum()),
    papuan7_direct=int(((S.inversion_overlap == 'direct') & S.papuan_shared).sum()),
    stretches_direct=S[S.inversion_overlap == 'direct'].id.tolist(),
    stretches_within_50kb=S[S.inversion_overlap == 'within_50kb'][['id', 'inversion_nearest_bp', 'inversion_ids_within_50kb']].to_dict('records'),
    min_nearest_inversion_bp_among_non_overlapping=int(S[S.inversion_overlap_bp == 0].inversion_nearest_bp[S[S.inversion_overlap_bp == 0].inversion_nearest_bp >= 0].min()) if ((S.inversion_overlap_bp == 0) & (S.inversion_nearest_bp >= 0)).any() else None,
    blockD_exact=dict(inversion_overlap_bp=bd_struct['inversion_overlap_bp'], inversion_nearest_bp=bd_struct['inversion_nearest_bp']))
res['segmental_duplications'] = dict(
    source='UCSC hg19 genomicSuperDups (https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/genomicSuperDups.txt.gz)',
    n_records=int(len(sd)), segdup_union_bp=union_bp(SD),
    all34_direct=int((S.segdup_overlap == 'direct').sum()),
    all34_direct_ge50pct=int((S.segdup_overlap_frac >= 0.5).sum()),
    all34_within_50kb_only=int((S.segdup_overlap == 'within_50kb').sum()),
    papuan7_direct=int(((S.segdup_overlap == 'direct') & S.papuan_shared).sum()),
    stretches_direct=S[S.segdup_overlap == 'direct'][['id', 'segdup_overlap_bp', 'segdup_overlap_frac']].to_dict('records'),
    stretches_within_50kb=S[S.segdup_overlap == 'within_50kb'][['id', 'segdup_nearest_bp']].to_dict('records'),
    blockD_exact=dict(segdup_overlap_bp=bd_struct['segdup_overlap_bp'], segdup_nearest_bp=bd_struct['segdup_nearest_bp']))
res['genes'] = dict(
    source='UCSC hg19 RefSeq refGene (https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz); exons from exonStarts/exonEnds, coding parts clipped to cdsStart/cdsEnd',
    class_counts=S.gene_class.value_counts().to_dict(),
    papuan7_class_counts=S[S.papuan_shared].gene_class.value_counts().to_dict(),
    flagged_immune_or_balancing=S[S.balancing_selection_or_immune_flag != 'none'][['id', 'balancing_selection_or_immune_flag']].to_dict('records'),
    mhc_region_hits=int(S.balancing_selection_or_immune_flag.str.contains('MHC').sum()),
    blockD_exact=dict(gene_class=bd_struct['gene_class'], genes_overlapping=bd_struct['genes_overlapping']))
res['papuan_shared_7'] = S[S.papuan_shared].id.tolist()

cols = ['id', 'chrom', 'hg19_start', 'hg19_end', 'hg38_start', 'hg38_end', 'len_bp', 'is_blockD_window', 'papuan_shared', 'ocn_carriers', 'neanderthal', 'ballito',
         'trace_SUPER_den_bp', 'trace_SUPER_nea_bp', 'trace_SUPER_any_bp', 'trace_SUPER_haps_overlap', 'trace_SUPER_nearest_bp_same_chrom',
         'trace_OCN_DEN_haps_overlap', 'trace_OCN_DEN_bp',
         'hubisz2020_S1_SupDen_partial_bp', 'hubisz2020_S1_nearest_bp', 'hubisz2020_S2_SupNea_partial_bp',
         'inversion_overlap', 'inversion_overlap_bp', 'inversion_nearest_bp', 'inversion_ids_within_50kb',
         'segdup_overlap', 'segdup_overlap_bp', 'segdup_overlap_frac', 'segdup_nearest_bp',
         'gene_class', 'exon_overlap_bp', 'cds_overlap_bp', 'gene_body_overlap_bp', 'genes_overlapping', 'genes_within_50kb', 'nearest_gene', 'nearest_gene_dist_bp',
         'balancing_selection_or_immune_flag']
for c in cols:
    if S[c].dtype == float and c not in ('segdup_overlap_frac',): S[c] = S[c].astype(int)
out = S[cols].copy()
out.insert(0, 'label', 'Denisovan-looking DNA (untested hypothesis)')
out.to_csv(f'{OUT}/superarchaic_inversions_genes_34.tsv', sep='\t', index=False)
json.dump(res, open(f'{OUT}/summary_superarchaic_checks.json', 'w'), indent=1, default=str)
print(json.dumps({k: res[k] for k in ['trace_super_archaic', 'hubisz2020', 'inversions', 'segmental_duplications', 'genes']}, indent=1, default=str)[:12000])
