import json,glob,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R={}
for f in glob.glob('results/*.json'):
    d=json.load(open(f)); R[d['name']]=d
E=lambda n,k='thr10_div0':R[n]['expected_tracts_2p8Gb'][k]
fig=plt.figure(figsize=(11,13)); fig.patch.set_facecolor('white')
fig.text(0.5,0.975,'Could the chromosome 10 "Denisovan-like" stretch be just luck?',ha='center',fontsize=18,weight='bold')
fig.text(0.5,0.952,'Computer simulation of human family trees (untested hypothesis; simple textbook models, not fitted to real data)',ha='center',fontsize=11,color='#444')
ax=fig.add_axes([0.36,0.53,0.50,0.38])
rows=[('Luck only, split 750k yrs ago (4 versions)',[E(n) for n in R if n.startswith('ILS_split750')],'#4a7bb7'),
('Luck only, split 600k yrs ago (4 versions)',[E(n) for n in R if n.startswith('ILS_split600')],'#4a7bb7'),
('Luck only, middle model (650k yrs)',[E('ILS_base')],'#1f4e8c'),
('Mixing: 1% pulse 250k yrs ago',[E('MIX_f0.01_t250ka')],'#c0392b'),
('Mixing: 1% pulse 150k yrs ago',[E('MIX_f0.01_t150ka')],'#c0392b'),
('Mixing: 1% pulse 100k yrs ago',[E('MIX_f0.01_t100ka')],'#c0392b'),
('Mixing: 1% pulse 50k yrs ago',[E('MIX_f0.01_t50ka')],'#c0392b')]
for i,(lab,v0,c) in enumerate(rows):
    v0=np.array(v0); v=np.maximum(v0,0.1)
    if len(v)>1: ax.hlines(i,v.min(),v.max(),color=c,lw=6,alpha=0.35)
    ax.scatter(v,[i]*len(v),s=70,color=c,zorder=3)
    txt=('about %.0f'%v0.max()) if len(v)==1 else ('%.0f to %.0f'%(v0.min(),v0.max()))
    ax.text(1.03,i,txt,va='center',fontsize=10,transform=ax.get_yaxis_transform())
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows],fontsize=10)
ax.set_xscale('log'); ax.set_xlim(0.07,2000); ax.axvline(1,color='gray',ls=':')
ax.set_xticks([0.1,1,10,100,1000]); ax.set_xticklabels(['0.1\nor less','1','10','100','1,000'])
ax.set_xlabel('Expected number of look-alike stretches across the WHOLE genome',fontsize=11)
ax.set_title('Luck vs. mixing (DNA shuffling rate 0.52, same as the chr10 spot)',fontsize=12)
ax.grid(axis='x',alpha=0.3)
ax2=fig.add_axes([0.36,0.27,0.50,0.17])
labs=['slow (0.25)','chr10 spot (0.52)','faster (1.0)']; vals=[E('ILS_base_rec0.25'),E('ILS_base'),E('ILS_base_rec1.0')]
ax2.bar(labs,vals,color=['#7fa7d9','#1f4e8c','#b9cde8'])
for i,v in enumerate(vals): ax2.text(i,v+2,'%.0f'%v,ha='center',fontsize=11)
ax2.set_ylim(0,80); ax2.set_ylabel('expected by luck\n(whole genome)',fontsize=10)
ax2.set_title('Luck only, middle model: slower shuffling keeps long stretches intact more often',fontsize=11)
ax2.set_xlabel('How fast DNA gets shuffled in a region (cM per Mb)',fontsize=10)
box=("What it means (still an untested hypothesis):\n"
"- Luck alone can make a few stretches like this: about 0 to 95 across the genome, about 19 in the middle model.\n"
"   So ONE stretch like chr10 is not proof of ancient mixing on its own.\n"
"- If it has to be as close to the Denisovan as we measured (2.2 differences per 10,000 letters), luck drops to about 1.\n"
"- Ancient mixing of just 1% would make hundreds (about 200 to 800).\n"
"- The real test: count look-alike stretches in real genomes. A handful fits luck; hundreds would point to mixing.\n"
"Method: msprime family-tree simulation; mutation 1.25e-8 per letter per generation;\n"
"1,000 Mb simulated per luck model, 600 Mb per mixing model.")
fig.text(0.04,0.03,box,fontsize=10.2,va='bottom',bbox=dict(boxstyle='round',fc='#f6f6f0',ec='#999'),linespacing=1.5)
fig.savefig('../plots/stageZ2_luck_sim.png',dpi=110)
