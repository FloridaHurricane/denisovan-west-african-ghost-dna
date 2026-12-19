# Cross-check: TRACE ghost frequencies at the D&S 2020 Table 1 protein-coding genes (hg38 gene spans from HPA v26.0)
import pandas as pd, numpy as np
O="/workspace/ghost-dna/overlap/"; H="/workspace/ghost-dna/highfreq/"
hp=pd.read_csv(H+"scratch/proteinatlas.tsv",sep="\t",low_memory=False,usecols=["Gene","Chromosome","Position"])
G=["KCNIP4","MTFR2","TRPS1","HSD17B2","NF1"]; hp=hp[hp.Gene.isin(G)]
pops={"EUR":"eur","EAS":"eas","SAS":"sas","OCN":"ocn","LWK":"eafr","YRI":"wafr"}; B=1000; rows=[]
T={p:pd.read_csv(O+"trace_filtered/trace_t15000_%s.tsv.gz"%k,sep="\t") for p,k in pops.items()}
for _,g in hp.iterrows():
    c="chr"+g.Chromosome; s,e=map(int,g.Position.split("-")); nb=(e-s)//B+1; fr={}
    for p,t in T.items():
        n=t.ID.nunique(); x=t[(t.assign_label=="Ghost")&(t.chromosome==c)&(t.end>s)&(t.start<e)]; a=np.zeros(nb+1)
        for a0,b0 in zip(x.start,x.end): a[max(0,(a0-s)//B):max(0,min(nb,(b0-s)//B+1))]+=1
        fr[p]=a[:nb]/n
    pk=int(np.argmax(fr["YRI"]))
    rows.append(dict(gene=g.Gene,chrom=c,start=s,end=e,DS2020_YRI_freq={"KCNIP4":0.73,"MTFR2":0.67,"TRPS1":0.71,"HSD17B2":0.74,"NF1":0.83}[g.Gene],
      TRACE_max_YRI_freq_in_gene=round(fr["YRI"].max(),3),TRACE_LWK_at_YRI_peak=round(fr["LWK"][pk],3),TRACE_max_nonAfr_at_YRI_peak=round(max(fr[p][pk] for p in ["EUR","EAS","SAS","OCN"]),3)))
d=pd.DataFrame(rows); d.to_csv(H+"results/crosscheck_DS2020_table1_genes.csv",index=False); print(d.to_string())
