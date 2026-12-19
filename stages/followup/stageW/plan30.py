import numpy as np, pandas as pd, json
lines=open('scratch/seq.index').read().split('\n'); h=[i for i,l in enumerate(lines) if l.startswith('#ENA_FILE_PATH')][0]
import io
si=pd.read_csv(io.StringIO('\n'.join(lines[h:])),sep='\t'); si.columns=[c.lstrip('#') for c in si.columns]; si=si.set_index('SAMPLE_NAME')
z=np.load('/workspace/ghost-dna/followup/stageV/results/D_haps.npz',allow_pickle=True); isD=z['isD']; samp=list(z['samples'])
ped=pd.read_csv('scratch/ped.txt',sep=' ').set_index('SampleID')
d=isD[0::2].astype(int)+isD[1::2].astype(int)
df=pd.DataFrame(dict(sample=samp,Dcopies=d,pop=[ped.loc[s,'Population'] for s in samp])); df=df[df['pop'].isin(['YRI','LWK'])].copy()
print(df.groupby(['pop','Dcopies']).size().unstack(fill_value=0))
df['in2504']=df['sample'].isin(si.index)
df['reads']=[si.loc[s,'READ_COUNT'] if s in si.index else np.nan for s in df['sample']]; df['bases']=[si.loc[s,'BASE_COUNT'] if s in si.index else np.nan for s in df['sample']]
df['path']=[si.loc[s,'ENA_FILE_PATH'] if s in si.index else None for s in df['sample']]
print(df.in2504.sum(), len(df)); print((df.bases/3.1e9).describe().round(1).to_dict())
homD=df[df.Dcopies==2]; non=df[df.Dcopies==0]
sel_non=pd.concat([non[non['pop']=='YRI'].sample(5,random_state=5), non[non['pop']=='LWK'].sample(5,random_state=5)])
sel=pd.concat([homD.assign(group='homD'), sel_non.assign(group='noD')]); print(sel[['sample','pop','Dcopies','group','reads','path']].to_string())
sel.to_csv('results/stageW_30x_sample_plan.tsv',sep='\t',index=False)
