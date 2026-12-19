#!/usr/bin/env python3
"""Check (c): light selection scan around chr10 block D (hg19 chr10:66.30-66.60 Mb): Tajima's D in 10-kb windows
for 1000G African and non-African groups, plus D-carrier vs non-carrier Africans; ENCODE cCRE lookup.
UNTESTED HYPOTHESIS WORK. Region slice of 1000 Genomes Phase 3 only."""
import sys, gzip, json, os
import numpy as np
sys.path.insert(0, '/workspace/ghost-dna/followup/stageE'); import elib as L
FU = '/workspace/ghost-dna/catalog/followup/'; SC = FU + 'scratch/'; L.LOG = FU + 'bytes_followup.log'
G1K = 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr%s.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
S, E = 66300000, 66600000
B0, B1 = 66424408, 66458668
tbi_fn = SC + 'idx/1kg_chr10.tbi'
if not os.path.exists(tbi_fn):
    open(tbi_fn, 'wb').write(gzip.decompress(L.http(G1K % '10' + '.tbi', tag='tbi_1kg_10')))
refs = L.parse_tbi(open(tbi_fn, 'rb').read())
txt = L.fetch_until(G1K % '10', *L.start_voff(refs, '10', S, E), E, '1kg_blockD_300kb')
hb = L.http(G1K % '10', 0, 200000, tag='1kg_hdr10')
for line in b''.join(dd for _, _, dd in L.bgzf_iter2(hb)).split(b'\n'):
    if line.startswith(b'#CHROM'): hdr = line.decode().split('\t')[9:]
rows = []; pos = []
panel = {}
for line in open(SC + '1kg_panel.txt'):
    f = line.strip().split('\t')
    if len(f) >= 3 and f[0] != 'sample': panel[f[0]] = (f[1], f[2])
for line in txt.split(b'\n'):
    if line.startswith(b'#CHROM'):
        hdr = line.decode().split('\t')[9:]; continue
    if not line or line[0] == 35: continue
    f = line.split(b'\t')
    p = int(f[1])
    if p < S or p > E or len(f[3]) != 1 or len(f[4]) != 1: continue
    g = f[9:]
    h = np.zeros(len(g) * 2, np.int8)
    for j, s in enumerate(g):
        h[2 * j] = 1 if s[0:1] == b'1' else 0; h[2 * j + 1] = 1 if s[2:3] == b'1' else 0
    rows.append(h); pos.append(p)
Gm = np.array(rows); pos = np.array(pos)
pop_of_hap = []
for s in hdr:
    pop_of_hap += [panel.get(s, ('?', '?'))] * 2
pops = np.array([p[0] for p in pop_of_hap]); sup = np.array([p[1] for p in pop_of_hap])
print('sites', len(pos), 'haps', Gm.shape[1])

# block D carriers: haplotypes with >=80% of D-diagnostic alleles inside the block
inb = (pos >= B0) & (pos <= B1)
afr = sup == 'AFR'
Gb = Gm[inb]
faD_proxy = None
# define D allele per site by majority among AFR haplotypes that... simpler: cluster by Africa-private markers as catalog
A = Gm[:, afr]
score = None
# use minor allele pattern: sites where ALT freq in AFR between 5% and 30% and ~0 outside Africa
fo = Gm[:, sup != 'AFR'].mean(1); fa = A.mean(1)
priv = inb & (((fa >= 0.025) & (fo <= 0.01)) | ((fa <= 0.975) & (fo >= 0.99)))
P = Gm[priv][:, afr].astype(float)
flip = (fa[priv] <= 0.975) & (fo[priv] >= 0.99)
P[flip] = 1 - P[flip]
sc = P.mean(0)
afr_idx = np.where(afr)[0]
carriers = afr_idx[sc >= 0.5]; noncarr = afr_idx[sc < 0.5]
print('carriers', len(carriers), 'noncarriers', len(noncarr), 'priv sites', int(priv.sum()))

def tajd(M):
    n = M.shape[1]
    if n < 4 or M.shape[0] == 0: return np.nan, 0
    ac = M.sum(1)
    keep = (ac > 0) & (ac < n)
    Mk = M[keep]; ac = ac[keep]
    S = len(ac)
    if S < 2: return np.nan, S
    p = ac / n
    pi = float((2 * ac * (n - ac) / (n * (n - 1))).sum())
    a1 = sum(1.0 / i for i in range(1, n)); a2 = sum(1.0 / i ** 2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1)); b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1; c2 = b2 - (n + 2) / (a1 * n) + a2 / a1 ** 2
    e1 = c1 / a1; e2 = c2 / (a1 ** 2 + a2)
    D = (pi - S / a1) / np.sqrt(e1 * S + e2 * S * (S - 1))
    return float(D), S

groups = {'AFR_all': np.where(afr)[0], 'AFR_noncarriers': noncarr, 'EUR': np.where(sup == 'EUR')[0],
          'EAS': np.where(sup == 'EAS')[0], 'SAS': np.where(sup == 'SAS')[0], 'nonAFR_EUR_EAS_SAS': np.where(np.isin(sup, ['EUR', 'EAS', 'SAS']))[0]}
for pp in ['YRI', 'ESN', 'GWD', 'MSL', 'LWK']:
    groups['AFR_' + pp] = np.where(pops == pp)[0]
res = {'groups': {k: int(len(v)) for k, v in groups.items()}, 'windows': []}
for w0 in range(S, E, 10000):
    w1 = w0 + 10000
    m = (pos >= w0) & (pos < w1)
    row = {'start': w0, 'end': w1, 'overlaps_blockD': bool(w0 < B1 and w1 > B0)}
    for k, idx in groups.items():
        D, Sn = tajd(Gm[m][:, idx])
        row[k] = None if np.isnan(D) else round(D, 3)
        row[k + '_S'] = Sn
    res['windows'].append(row)
# block itself
m = inb
row = {'start': B0, 'end': B1, 'overlaps_blockD': True, 'label': 'block D exact'}
for k, idx in groups.items():
    D, Sn = tajd(Gm[m][:, idx]); row[k] = None if np.isnan(D) else round(D, 3); row[k + '_S'] = Sn
res['blockD_exact'] = row
# percentile of block windows vs the rest of the 300 kb for AFR_all
afr_vals = [r['AFR_all'] for r in res['windows'] if r['AFR_all'] is not None]
blk = [r for r in res['windows'] if r['overlaps_blockD']]
res['AFR_all_window_range'] = [min(afr_vals), max(afr_vals)]
json.dump(res, open(FU + 'results/checkC_blockD_selection.json', 'w'), indent=1)
keys = ['AFR_all', 'AFR_noncarriers', 'EUR', 'EAS', 'SAS', 'AFR_YRI', 'AFR_ESN', 'AFR_GWD', 'AFR_MSL', 'AFR_LWK']
print('groups', res['groups'])
print('window    ' + ' '.join(f'{k:>15s}' for k in keys))
for r in res['windows']:
    print(f"{r['start']}{'*' if r['overlaps_blockD'] else ' '} " + ' '.join(f"{str(r[k]):>15s}" for k in keys))
print('BLOCK     ' + ' '.join(f"{str(row[k]):>15s}" for k in keys))
