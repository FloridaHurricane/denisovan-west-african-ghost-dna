import csv, gzip, sys, os
csv.field_size_limit(1 << 30)
T = 'extracted/trace_zenodo/data/tables/'
files = {'wafr': T+'trace_t15000_wafr.csv.gz','eafr': T+'trace_t15000_eafr.csv.gz','eur': T+'trace_t15000_eur.csv.gz',
         'eas': T+'trace_t15000_eas.csv.gz','sas': T+'trace_t15000_sas.csv.gz','ocn': T+'trace_t15000_ocn.csv.gz',
         't31500_den': T+'trace_t31500_den.csv.gz','t31500_nea': 'extracted/trace_zenodo/for_plotting/trace_t31500_nea.csv.gz'}
def nums(s):
    out=[]
    for x in s.split(','):
        x=x.strip()
        if x in ('','NA','nan','None'): continue
        try: out.append(float(x))
        except ValueError: pass
    return out
def summ(s):
    v=[x for x in nums(s) if x>0]
    if not v: return ('','','',0)
    v.sort(); n=len(v); med=v[n//2] if n%2 else 0.5*(v[n//2-1]+v[n//2])
    return (round(med,1), round(v[0],1), round(v[-1],1), n)
for k,f in files.items():
    n=0
    with gzip.open(f,'rt') as fh, gzip.open(f'slim/{k}.slim.tsv.gz','wt') as out:
        rd=csv.DictReader(fh)
        out.write('\t'.join(['chrom','start','end','len_bp','len_cM','mean_posterior','assign_label','samplename','ID','t1_med','t1_min','t1_max','t1_n','t2_med','t2_min','t2_max','t2_n','nderived','ND00','ND10','ND01','ND11','nd00_prop','nd10_prop','nd01_prop','nea_prop','den_prop','nYRI','ibdmix_assign','hmmix_assign'])+'\n')
        for r in rd:
            a=summ(r.get('t1s','')); b=summ(r.get('t2s',''))
            vals=[r['chromosome'],r['start'],r['end'],r['length(bp)'],r['length(cM)'],r['mean_posterior'],r['assign_label'],r['samplename'],r['ID'],*a,*b,
                  r.get('nderived',''),r.get('ND00',''),r.get('ND10',''),r.get('ND01',''),r.get('ND11',''),r.get('nd00_prop',''),r.get('nd10_prop',''),r.get('nd01_prop',''),r.get('nea_prop',''),r.get('den_prop',''),r.get('nYRI',''),r.get('ibdmix_assign',''),r.get('hmmix_assign','')]
            out.write('\t'.join(map(str,vals))+'\n'); n+=1
    print(k,n,flush=True)
