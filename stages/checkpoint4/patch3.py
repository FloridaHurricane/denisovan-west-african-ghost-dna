s=open("stage2_sim.py").read()
i=s.index("            # dilution"); j=s.index("        o[\"LL_real_R_under_outside\"]")
new='''            o["LL_real_S_under_inside"]=round(ll(obs["S_shared_any"],IN.sum(0)),1); o["LL_real_S_under_outside"]=round(ll(obs["S_shared_any"],OUT.sum(0)),1)
            # dilution: predicted (inside-mix minus outside) contrast if only a fraction pi (by bp) of the real 'shared' set were true shared-ghost tracts
            dens_in=IN.sum(0)/bp.sum(); dens_out=OUT.sum(0)/(tot.sum()-bp.sum()); ho=hi_lo(dens_out)[0]
            o["dilution_predicted_contrast"]={str(p):round(float(hi_lo(p*dens_in+(1-p)*dens_out)[0]-ho),3) for p in (0.1,0.25,0.5,1.0)}
'''
s=s[:i]+new+s[j:]
s=s.replace('''            o["LL_real_S_under_inside"]=round(ll(obs["S_shared_any"],IN.sum(0)),1); o["LL_real_S_under_outside"]=round(ll(obs["S_shared_any"],OUT.sum(0)),1)
            o["LL_real_S_under_inside"]''','''            o["LL_real_S_under_inside"]''',1) if False else s
s=s.replace('''pi_max(upper95,any/freq) %s | ''','''contrast@pi=.1/.25/.5 %s | ''').replace('''(a.get("dilution_pi_max_consistent_with_observed_upper95"),f.get("dilution_pi_max_consistent_with_observed_upper95"))''','''tuple(f.get("dilution_predicted_contrast",{}).get(k) for k in ("0.1","0.25","0.5"))''')
open("stage2_sim.py","w").write(s)
