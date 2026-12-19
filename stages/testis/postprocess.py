import pandas as pd
pd.set_option('display.width',250)
R=pd.read_csv('results/enrichment_by_set.csv')
R['raw_ratio_vs_matched']=R.testis_mean/R.matched_mean.where(R.matched_mean>0)
R['raw_ratio_vs_control_all']=R.testis_mean/R.control_all_mean.where(R.control_all_mean>0)
R.to_csv('results/enrichment_by_set.csv',index=False)
for fl in (50000,0):
  print('flank',fl)
  x=R[R.flank_bp==fl]
  print(x[['set','metric','testis_mean','matched_mean','raw_ratio_vs_matched','ratio_vs_matched','null_ratio_2.5_matched','null_ratio_97.5_matched','p_two_sided_matched','p_depletion_matched','raw_ratio_vs_control_all','p_two_sided_control_all']].round(4).to_string(index=False))
C=pd.read_csv('results/shared_vs_yri_only.csv')
print(C[['shared_set','yri_only_set','flank_bp','metric','ratio_shared_vs_matched','ratio_yri_only_vs_matched','ratio_of_ratios','p_shift_null_two_sided','p_label_permutation_two_sided']].round(3).to_string(index=False))
