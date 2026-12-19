s=open("stage2_plot.py").read()
i=s.index('txt=('); j=s.index('ax.text(0,1,txt')
new='''import textwrap
dT=R["hi_excess_differences"]["T_YRIonly_2 - R_rest"]["diff"]; dW=R["hi_excess_differences"]["W_DS_ge10 - R_rest"]["diff"]
paras=["VERDICT (untested hypothesis): no detectable difference (inconclusive).",
 "The Yoruba high-frequency excess is spread across the genome. It is NOT concentrated in TRACE's all-human ghost tracts: it is LOWER there (shared minus rest = %.2f, 95%% CI %.2f to %.2f), while simulated all-human-ghost models predict +0.8 to +1.8 (panel D)."%(ob["diff"],ob["CI95"][0],ob["CI95"][1]),
 "TRACE Yoruba-only tracts and D&S windows look like the rest (differences %.2f and %.2f), so a separate West-Africa-only group is neither supported nor excluded."%(dT,dW),
 "Caveat: D&S windows are chosen from the same genotypes, so their shape is circular (bands in panel B). Only ~200 informative sites per middle bin per set: CIs are about +-0.15."]
txt="\\n\\n".join(textwrap.fill(p,52) for p in paras)
'''
s=s[:i]+new+s[j:]
s=s.replace('fontsize=9.5,family="monospace"','fontsize=8.8')
s=s.replace('ax.set_ylabel("high-frequency excess: shared tracts minus rest")','ax.set_ylim(-1,2.3); ax.set_ylabel("high-frequency excess: shared tracts minus rest")')
open("stage2_plot.py","w").write(s)
