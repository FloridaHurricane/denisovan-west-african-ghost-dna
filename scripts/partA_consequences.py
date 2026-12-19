#!/usr/bin/env python3
"""GD-76 Part A: tabulate VEP consequences (any transcript) of diagnostic deep-copy SNPs, rsIDs, and Denisovan allele state."""
import json, csv
O='/workspace/ghost-dna/catalog/traits_and_two_waves/'
d=json.load(open(O+'vep_diagnostic_snps.json'))
rows=list(csv.DictReader(open(O+'diagnostic_deep_snps_34.tsv'),delimiter='\t'))
INTEREST={'missense_variant','stop_gained','stop_lost','start_lost','splice_donor_variant','splice_acceptor_variant','splice_region_variant',
 'splice_donor_region_variant','splice_polypyrimidine_tract_variant','splice_donor_5th_base_variant','5_prime_UTR_variant','3_prime_UTR_variant','synonymous_variant','frameshift_variant','inframe_deletion'}
def index(lst, asm):
    m={}
    for x in lst: m[x['input']]=x
    return m
m37=index(d['grch37'],37); m38=index(d['grch38'],38)
out=[]
for r in rows:
    k37='%s %s %s %s/%s 1'%(r['chrom'][3:],r['hg19_pos'],r['hg19_pos'],r['ref'],r['alt'])
    k38='%s %s %s %s/%s 1'%(r['chrom'][3:],r['hg38_pos'],r['hg38_pos'],r['ref'],r['alt'])
    x37=m37[k37]; x38=m38.get(k38)
    rs=[v['id'] for v in x37.get('colocated_variants',[]) if v['id'].startswith('rs')]
    rs38=[v['id'] for v in (x38 or {}).get('colocated_variants',[]) if v['id'].startswith('rs')]
    def cons(x):
        res=[]
        for t in (x or {}).get('transcript_consequences',[]) or []:
            hit=set(t['consequence_terms'])&INTEREST
            if hit: res.append(t)
        return res
    c37=cons(x37); c38=cons(x38)
    def desc(cs):
        s=[]
        for t in cs:
            e='%s:%s'%(t.get('gene_symbol'),'+'.join(t['consequence_terms']))
            if 'amino_acids' in t: e+=' %s%s%s'%(t['amino_acids'].split('/')[0],t.get('protein_start',''),t['amino_acids'].split('/')[-1])
            if t.get('canonical'): e+=' [canonical]'
            if 'sift_prediction' in t: e+=' SIFT=%s(%s)'%(t['sift_prediction'],t.get('sift_score'))
            if 'polyphen_prediction' in t: e+=' PolyPhen=%s(%s)'%(t['polyphen_prediction'],t.get('polyphen_score'))
            if t.get('biotype')!='protein_coding': e+=' {%s}'%t.get('biotype')
            s.append(e)
        return ' ; '.join(sorted(set(s)))
    r2=dict(r); r2.update(rsid=rs[0] if rs else '.', rsid_hg38=rs38[0] if rs38 else '.',
        vep37_most_severe=x37['most_severe_consequence'], vep38_most_severe=(x38 or {}).get('most_severe_consequence','.'),
        vep37_coding_utr_splice=desc(c37), vep38_coding_utr_splice=desc(c38))
    out.append(r2)
with open(O+'diagnostic_deep_snps_34_annotated.tsv','w') as fh:
    w=csv.DictWriter(fh,fieldnames=list(out[0]),delimiter='\t'); w.writeheader(); w.writerows(out)
print('rs mismatch hg19 vs hg38:', sum(1 for r in out if r['rsid']!=r['rsid_hg38']))
for r in out:
    txt=r['vep37_coding_utr_splice']+' '+r['vep38_coding_utr_splice']
    if any(k in txt for k in ('missense','stop_','splice_donor_variant','splice_acceptor_variant','start_lost')) or r['vep38_most_severe'] in ('missense_variant','splice_acceptor_variant'):
        print(r['id'][16:], r['hg19_pos'], r['hg38_pos'], r['ref'], r['alt'], 'deep=',r['deep_allele'],'anc=',r['ancestral_allele'], r['rsid'], r['rsid_hg38'], 'den=',r['denisovan_alleles'], r['denisovan_state'], 'dAF',r['delta_af'])
        print('    37:', r['vep37_most_severe'], '|', r['vep37_coding_utr_splice'][:600])
        print('    38:', r['vep38_most_severe'], '|', r['vep38_coding_utr_splice'][:900])
