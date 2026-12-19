import pandas as pd, numpy as np, json, collections
POPS=['wafr','eafr','eur','eas','sas','ocn']
T={k:pd.read_csv(f'slim/{k}.slim.tsv.gz',sep='\t') for k in POPS}
NH={k:int(T[k].ID.nunique()) for k in POPS}
R=pd.read_csv('results/catalog203_trace_overlap.tsv',sep='\t')

def region_stats(c,s,e):
    out={}
    for k in POPS:
        d=T[k][(T[k].chrom==c)&(T[k].end>s)&(T[k].start<e)]
        o={}
        for lab,g in d.groupby('assign_label'):
            cov=collections.defaultdict(int)
            for _,x in g.iterrows(): cov[x.ID]+=max(0,min(e,x.end)-max(s,x.start))
            rep=g.sort_values('len_bp').groupby(['start','end']).first()
            o[lab]=dict(segments=int(len(g)),haps_any_overlap=int(g.ID.nunique()),haps_cov_ge50pct=int(sum(v>=0.5*(e-s) for v in cov.values())),
                        hap_fraction_cov_ge50pct=round(sum(v>=0.5*(e-s) for v in cov.values())/NH[k],4),
                        median_posterior=float(g.mean_posterior.median()),
                        t1_median_of_segment_medians=float(g.t1_med.median()),t2_median_of_segment_medians=float(g.t2_med.median()),
                        nd00_prop_median=float(pd.to_numeric(g.nd00_prop,errors='coerce').median()),nd01_prop_median=float(pd.to_numeric(g.nd01_prop,errors='coerce').median()),
                        distinct_segment_coords=[[int(a),int(b),int(n)] for (a,b),n in g.groupby(['start','end']).size().items()])
        out[k]=dict(n_haplotypes=NH[k],labels=o)
    return out
BD_exact=('chr10',64664651,64698911)
cat_bd=R[R.id=='34kb_afr10_ge50_chr10_66426000'].iloc[0]
blockD=dict(
  exact_blockD=dict(hg19='chr10:66,424,408-66,458,668',hg38='chr10:64,664,651-64,698,911',trace=region_stats(*BD_exact)),
  catalog_window=dict(id=cat_bd.id,hg19=f"chr10:{cat_bd.hg19_start}-{cat_bd.hg19_end}",hg38=f"chr10:{cat_bd.hg38_start}-{cat_bd.hg38_end}",trace=region_stats('chr10',int(cat_bd.hg38_start),int(cat_bd.hg38_end))))
# bin-level shared status across exact block D
json.dump(blockD,open('results/blockD_trace_detail.json','w'),indent=1)
for name in ['exact_blockD','catalog_window']:
    print('=====',name)
    for k in POPS:
        v=blockD[name]['trace'][k]
        print(k, v['n_haplotypes'], {lab:(x['haps_cov_ge50pct'],x['haps_any_overlap'],x['median_posterior'],x['t1_median_of_segment_medians'],x['t2_median_of_segment_medians'],x['nd00_prop_median'],x['nd01_prop_median']) for lab,x in v['labels'].items()})
