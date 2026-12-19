#!/usr/bin/env python3
"""Check (a): Altai Denisovan (Denisova 3) data quality at chr10 block D: read depth, mapping quality,
and whether the Denisovan carries the D version on one copy or both at the shared derived sites.
Sources: cached Stage Y slice (diagnostic sites), public Denisova snpAD all-sites VCF (DP, GQ) and the public
Denisova Pinky BAM (T_hg19_1000g.bam, MPI-EVA), both read by region only. UNTESTED HYPOTHESIS WORK."""
import sys, gzip, json, collections, os, shutil
import numpy as np, pysam
sys.path.insert(0, '/workspace/ghost-dna/followup/stageE'); import elib as L
FU = '/workspace/ghost-dna/catalog/followup/'; L.LOG = FU + 'bytes_followup.log'
S19, E19 = 66424408, 66458668   # hg19 block D
FL = 100000
out = {}

# 1) diagnostic sites: African-D >=0.9, African non-D <=0.1 (same rule as Stage Z12), from cached Stage Y slice
d = np.load('/workspace/ghost-dna/followup/stageY/haplotype_slices/chr10_D.npz', allow_pickle=True)
hs = np.load('/workspace/ghost-dna/followup/stageY/results/hap_scores_chr10D.npz', allow_pickle=True)
p19 = d['pos19']; ref = d['ref'].astype(str); alt = d['alt'].astype(str)
H = np.unpackbits(d['H'], axis=1)[:, :int(d['nhap'])]
region = hs['region'].astype(str); dataset = hs['dataset'].astype(str); score = hs['score'].astype(float)
ok = np.isin(dataset, ['1KG', 'HGDP'])
is_afr = ok & (((dataset == '1KG') & (region == '1KG_AFR')) | ((dataset == 'HGDP') & (region == 'AFRICA')))
afrD = np.where(is_afr & (score >= 0.8))[0]; afrN = np.where(is_afr & (score < 0.2))[0]
inb = (p19 >= S19) & (p19 <= E19)
diag = {}  # pos19 -> (D allele, ordinary allele, den copies of D allele in slice, den_gq)
for i in np.where(inb)[0]:
    aD = H[i, afrD].mean(); aN = H[i, afrN].mean()
    if aD >= 0.9 and aN <= 0.1: diag[int(p19[i])] = (alt[i], ref[i], int(d['den'][i]), float(d['den_gq'][i]))
    elif aD <= 0.1 and aN >= 0.9: diag[int(p19[i])] = (ref[i], alt[i], 2 - int(d['den'][i]) if d['den'][i] >= 0 else -1, float(d['den_gq'][i]))
out['n_diagnostic_sites'] = len(diag)
out['n_afrD_haps'] = int(len(afrD)); out['n_afrNonD_haps'] = int(len(afrN))

# 2) Denisova snpAD VCF: DP and GQ for every callable base in block and flanks
U = 'https://cdna.eva.mpg.de/neandertal/Vindija/VCF/Denisova/chr10_mq25_mapab100.vcf.gz'
refs = L.parse_tbi(gzip.decompress(L.http(U + '.tbi', tag='den_tbi10')))
txt = L.fetch_until(U, *L.start_voff(refs, '10', S19 - FL, E19 + FL), E19 + FL, 'den_vcf_blockD')
vcf = {}
for line in txt.split(b'\n'):
    if not line or line[0] == 35: continue
    f = line.split(b'\t'); p = int(f[1])
    if p < S19 - FL or p > E19 + FL: continue
    fmt = dict(zip(f[8].split(b':'), f[9].split(b':')))
    gt = fmt.get(b'GT', b'.').decode()
    vcf[p] = {'gt': gt, 'dp': int(fmt.get(b'DP', b'-1')), 'gq': int(fmt.get(b'GQ', b'-1')), 'ref': f[3].decode(),
              'alt': f[4].decode(), 'filter': f[6].decode()}
def summ(lo, hi):
    ks = [p for p in vcf if lo <= p <= hi]
    called = [p for p in ks if vcf[p]['gt'] not in ('.', './.') and '.' not in vcf[p]['gt']]
    dp = np.array([vcf[p]['dp'] for p in called]); gq = np.array([vcf[p]['gq'] for p in called])
    het = sum(1 for p in called if len(set(vcf[p]['gt'].replace('|', '/').split('/'))) > 1)
    return {'bases_listed': len(ks), 'bases_called': len(called), 'called_fraction_of_span': round(len(called) / (hi - lo + 1), 4),
            'dp_mean': round(float(dp.mean()), 2), 'dp_median': float(np.median(dp)), 'dp_min': int(dp.min()),
            'frac_dp_ge20': round(float((dp >= 20).mean()), 4), 'gq_median': float(np.median(gq)),
            'frac_gq_ge30': round(float((gq >= 30).mean()), 4), 'het_sites': het, 'frac_het': round(het / max(1, len(called)), 5)}
out['vcf_blockD'] = summ(S19, E19)
out['vcf_left_flank_100kb'] = summ(S19 - FL, S19 - 1)
out['vcf_right_flank_100kb'] = summ(E19 + 1, E19 + FL)

# per diagnostic site from VCF
rows = []
for p, (da, oa, dcopy, dgq) in sorted(diag.items()):
    v = vcf.get(p)
    if v is None:
        rows.append({'pos19': p, 'D': da, 'ord': oa, 'vcf': 'not_listed'}); continue
    g = v['gt'].replace('|', '/').split('/')
    if '.' in g: alleles = None
    else:
        al = [v['ref']] + [a for a in v['alt'].split(',') if a != '.']
        alleles = ''.join(al[int(x)] for x in g)
    rows.append({'pos19': p, 'D': da, 'ord': oa, 'den_alleles': alleles, 'copies_D': alleles.count(da) if alleles else None,
                 'dp': v['dp'], 'gq': v['gq'], 'slice_copies_D': dcopy})
out['diagnostic_rows'] = rows
c = collections.Counter(r.get('copies_D') for r in rows)
out['diagnostic_den_copies_of_D'] = {str(k): v for k, v in c.items()}

# 3) BAM pileup: depth, MAPQ, and read-level allele counts at diagnostic sites
bam = pysam.AlignmentFile('https://cdna.eva.mpg.de/denisova/alignments/T_hg19_1000g.bam', 'rb')
def depth_profile(lo, hi):
    cov = np.zeros(hi - lo + 1); covq = np.zeros(hi - lo + 1)
    mq = []
    for col in bam.pileup('10', lo - 1, hi, truncate=True, min_base_quality=0, stepper='all'):
        i = col.reference_pos - (lo - 1)
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip: continue
            cov[i] += 1
            if pr.alignment.mapping_quality >= 25: covq[i] += 1
    for a in bam.fetch('10', lo - 1, hi):
        mq.append(a.mapping_quality)
    mq = np.array(mq)
    return {'mean_depth': round(float(cov.mean()), 2), 'median_depth': float(np.median(cov)),
            'mean_depth_mapq25': round(float(covq.mean()), 2), 'frac_bases_depth_ge10': round(float((cov >= 10).mean()), 4),
            'reads': int(len(mq)), 'mapq_mean': round(float(mq.mean()), 2), 'frac_reads_mapq_ge25': round(float((mq >= 25).mean()), 4),
            'frac_reads_mapq0': round(float((mq == 0).mean()), 4)}
out['bam_blockD'] = depth_profile(S19, E19)
out['bam_left_flank_100kb'] = depth_profile(S19 - FL, S19 - 1)
out['bam_right_flank_100kb'] = depth_profile(E19 + 1, E19 + FL)
reads = []
tot_D = tot_O = tot_other = 0
for p, (da, oa, _, _) in sorted(diag.items()):
    cnt = collections.Counter()
    for col in bam.pileup('10', p - 1, p, truncate=True, min_base_quality=20, min_mapping_quality=25, stepper='nofilter'):
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or pr.query_position is None: continue
            cnt[pr.alignment.query_sequence[pr.query_position].upper()] += 1
    nD = cnt.get(da, 0); nO = cnt.get(oa, 0); oth = sum(cnt.values()) - nD - nO
    tot_D += nD; tot_O += nO; tot_other += oth
    reads.append({'pos19': p, 'D_reads': nD, 'ord_reads': nO, 'other': oth})
out['bam_diagnostic_reads'] = reads
out['bam_totals'] = {'D_reads': tot_D, 'ord_reads': tot_O, 'other': tot_other,
                     'sites_all_reads_D': sum(1 for r in reads if r['D_reads'] > 0 and r['ord_reads'] == 0),
                     'sites_mixed': sum(1 for r in reads if r['D_reads'] > 0 and r['ord_reads'] > 0),
                     'sites_all_reads_ord': sum(1 for r in reads if r['D_reads'] == 0 and r['ord_reads'] > 0),
                     'sites_no_coverage': sum(1 for r in reads if r['D_reads'] == 0 and r['ord_reads'] == 0)}
bam.close()
json.dump(out, open(FU + 'results/checkA_denisovan_quality.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k not in ('diagnostic_rows', 'bam_diagnostic_reads')}, indent=1))
