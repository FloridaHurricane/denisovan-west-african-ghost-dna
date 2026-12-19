s=open("stage2_sim.py").read()
s=s.replace('''        if IN.sum()>0 and o["masked_pct_of_genome"]>0.01:''','''        if IN.sum()>0 and o["masked_pct_of_genome"]>0.01:
            # dilution: if only a fraction pi (by bp) of the real 'shared' set were true shared-ghost tracts and the rest were ordinary genome,
            # what is the highest pi whose predicted excess is still <= the observed upper 95% bound / = observed point value?
            dens_in=IN.sum(0)/bp.sum(); dens_out=OUT.sum(0)/(tot.sum()-bp.sum()); ob_hi=real["sets"]["S_shared_any"]["hi_gt0.8_mid0.2-0.8"]
            piv=np.linspace(0,1,201); hv=np.array([hi_lo(p*dens_in+(1-p)*dens_out)[0] for p in piv])
            ok_up=piv[hv<=ob_hi["CI95"][1]]; ok_pt=piv[hv<=ob_hi["hi"]]
            o["dilution_pi_max_consistent_with_observed_upper95"]=round(float(ok_up.max()),3) if len(ok_up) else None
            o["dilution_pi_max_at_observed_point"]=round(float(ok_pt.max()),3) if len(ok_pt) else None''')
s=s.replace('''dLL_ALL %.0f"%(m,''','''pi_max(upper95) %s | dLL_ALL %.0f"%(m,''').replace('''f["inside_minus_outside_CI"],v["dLL_real_ALL_vs_best_sim_model"]))''','''f["inside_minus_outside_CI"],(a.get("dilution_pi_max_consistent_with_observed_upper95"),f.get("dilution_pi_max_consistent_with_observed_upper95")),v["dLL_real_ALL_vs_best_sim_model"]))''')
s=s.replace('pi_max(upper95) %s | dLL_ALL','pi_max(upper95,any/freq) %s | dLL_ALL')
open("stage2_sim.py","w").write(s)
