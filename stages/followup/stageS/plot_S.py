
import json
try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
except Exception as e:
    print('NO_MPL', e); raise SystemExit
d=json.load(open('/workspace/ghost-dna/followup/stageS/results/stageS_den_background.json'))['res']
names=['Random\n(genome)','Nearby\nwindows','Non-driver\nprivate','Driver\nwindows','San+Mbuti\nprivate']
vals=[d['bg_genomewide'][2],d['bg_local'][2],d['nondriver_private']['frac'],d['drivers']['frac'],d['san_private']['frac']]
ns=[d['bg_genomewide'][1],d['bg_local'][1],d['nondriver_private']['n'],d['drivers']['n'],d['san_private']['n']]
fig,ax=plt.subplots(figsize=(7,4))
b=ax.bar(names,[v*100 for v in vals],color=['#999','#999','#4a7','#d64','#47a'])
for r,v,n in zip(b,vals,ns): ax.text(r.get_x()+r.get_width()/2,v*100+0.5,f'{v*100:.1f}%\n(n={n})',ha='center',fontsize=8)
ax.set_ylabel('% of 10-kb windows with >=1 Yoruba\nhaplotype TRACE labels Denisovan-like')
ax.set_title('Stage S (untested hypothesis): TRACE DEN labels at Africa-private windows',fontsize=9)
ax.set_ylim(0,40); plt.tight_layout(); plt.savefig('/workspace/ghost-dna/followup/plots/stageS_den_background.png',dpi=130); print('OK')

