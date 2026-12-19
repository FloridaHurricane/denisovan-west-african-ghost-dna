# Checkpoint 4 stage 2: re-simulate ghost models and TAG ghost-ancestry tracts, so tracts "shared by all human populations"
# (as TRACE defines them) can be masked in the simulated Yoruba CSFS. UNTESTED-HYPOTHESIS WORK.
# Demography copied from ../simulate/sim.py (Gravel et al. 2011 OOA + Neanderthal pulse; msprime), extended with
#  (a) CEU and CHB samples (to define 'shared') and (b) a list of ghost pulses: "yri"-only pulses (43 ka, into YRI) and "all"-human pulses (before the OOA split).
import msprime, numpy as np, sys, os, time, json, hashlib
G_ARCH=29.0; MU=1.25e-8; RHO=1.0e-8; NYRI=50; NCEU=10; NCHB=10
def gen(y): return y/G_ARCH
def demography(p):
    d=msprime.Demography()
    N_A,N_AF,N_B,N_EU0,N_AS0=7310,14474,1861,1032,554; r_EU,r_AS=0.0038,0.0048
    T_AF,T_B,T_EUAS=148e3/25,51e3/25,23e3/25
    N_EU=N_EU0*np.exp(r_EU*T_EUAS); N_AS=N_AS0*np.exp(r_AS*T_EUAS)
    d.add_population(name="YRI",initial_size=N_AF,initially_active=True)
    d.add_population(name="CEU",initial_size=N_EU,growth_rate=r_EU)
    d.add_population(name="CHB",initial_size=N_AS,growth_rate=r_AS)
    d.add_population(name="B",initial_size=N_B); d.add_population(name="NEA",initial_size=3000)
    d.add_population(name="ANC",initial_size=p.get("N_anc",N_A))
    d.set_symmetric_migration_rate(["YRI","CEU"],2.5e-5); d.set_symmetric_migration_rate(["YRI","CHB"],0.78e-5); d.set_symmetric_migration_rate(["CEU","CHB"],3.11e-5)
    for i,g in enumerate(p["ghosts"]): d.add_population(name="G%d"%i,initial_size=g.get("N_G",25000))
    T_split_NS=gen(550e3)
    d.add_population_parameters_change(time=T_EUAS,population="CEU",growth_rate=0); d.add_population_parameters_change(time=T_EUAS,population="CHB",growth_rate=0)
    d.add_population_split(time=T_EUAS,derived=["CEU","CHB"],ancestral="B")
    d.add_symmetric_migration_rate_change(time=T_EUAS,populations=["YRI","B"],rate=15e-5)
    d.add_mass_migration(time=min(gen(50e3),T_B-1),source="B",dest="NEA",proportion=0.025)
    d.add_population_split(time=T_B,derived=["B"],ancestral="YRI")
    for i,g in enumerate(p["ghosts"]):
        d.add_mass_migration(time=gen(g["T_adm"]),source="YRI",dest="G%d"%i,proportion=g["f"])
    d.add_population_parameters_change(time=T_AF,population="YRI",initial_size=p.get("N_mod",N_A))
    d.add_mass_migration(time=gen(100e3),source="NEA",dest="YRI",proportion=0.02)
    d.add_population_split(time=T_split_NS,derived=["YRI","NEA"],ancestral="ANC")
    for i,g in enumerate(p["ghosts"]):
        Tg=gen(g["T_g"]); Tg=max(Tg,T_split_NS+1+i); d.add_population_split(time=Tg,derived=["G%d"%i],ancestral="ANC")
    d.sort_events(); return d
GROUPS={"YRI":range(0,2*NYRI),"CEU":range(2*NYRI,2*NYRI+2*NCEU),"CHB":range(2*NYRI+2*NCEU,2*NYRI+2*NCEU+2*NCHB)}
NS=2*NYRI+2*NCEU+2*NCHB
def one_chunk(d,p,seed,chunk,gids):
    samples=[msprime.SampleSet(NYRI,population="YRI",time=0,ploidy=2),msprime.SampleSet(NCEU,population="CEU",time=0,ploidy=2),
             msprime.SampleSet(NCHB,population="CHB",time=0,ploidy=2),msprime.SampleSet(1,population="NEA",time=gen(50e3),ploidy=2)]
    ts=msprime.sim_ancestry(samples=samples,demography=d,sequence_length=chunk,recombination_rate=RHO,random_seed=seed,record_migrations=True)
    ts=msprime.sim_mutations(ts,rate=MU,model=msprime.BinaryMutationModel(),discrete_genome=False,random_seed=seed+1)
    M=ts.tables.migrations
    # ghost pulses: records at the pulse time that involve a ghost population (all pulses of a given tag)
    recs={}
    for gi,g in enumerate(p["ghosts"]):
        t=gen(g["T_adm"]); sel=(np.abs(M.time-t)<1e-6)&((M.dest==gids[gi])|(M.source==gids[gi]))
        recs[gi]=(M.node[sel],M.left[sel],M.right[sel])
    nT=ts.num_trees; brk=np.array(list(ts.breakpoints()))
    cnt={k:np.zeros((len(p["ghosts"]),nT),int) for k in GROUPS}
    L=np.diff(brk)
    ghost_yri_bp=np.zeros(len(p["ghosts"]))
    for ti,tree in enumerate(ts.trees()):
        a,b=tree.interval
        for gi in recs:
            nd,le,ri=recs[gi]
            act=np.nonzero((le<b)&(ri>a))[0]
            if len(act)==0: continue
            ss=set()
            for j in act: ss.update(tree.samples(int(nd[j])))
            for k,rg in GROUPS.items(): cnt[k][gi,ti]=sum(1 for s in ss if s in rg)
            ghost_yri_bp[gi]+=cnt["YRI"][gi,ti]*(b-a)
    pos=ts.tables.sites.position
    t2=ts.dump_tables(); t2.migrations.clear(); ts2=t2.tree_sequence()
    keep=list(range(0,2*NYRI))+[NS,NS+1]
    ts3=ts2.simplify(samples=keep,filter_sites=True)
    G=ts3.genotype_matrix(); sp=ts3.tables.sites.position
    ti_site=np.searchsorted(brk,sp,side="right")-1
    kk=G[:,:2*NYRI].sum(1); aa=G[:,2*NYRI:].sum(1)
    out={}
    defs={"any":lambda gi:(cnt["YRI"][gi]>=1)&(cnt["CEU"][gi]>=1)&(cnt["CHB"][gi]>=1),
          "freq":lambda gi:(cnt["YRI"][gi]>=5)&(cnt["CEU"][gi]>=2)&(cnt["CHB"][gi]>=2)}
    T=np.zeros((101,3),np.int64); np.add.at(T,(kk,aa),1); out["all"]=T; out["bp_all"]=chunk
    for dn,fn in defs.items():
        sh=np.zeros(nT,bool)
        for gi in recs: sh|=fn(gi)
        m=sh[ti_site]; Tm=np.zeros((101,3),np.int64); np.add.at(Tm,(kk[m],aa[m]),1)
        out["in_"+dn]=Tm; out["bp_"+dn]=float((L*sh).sum())
    out["ghost_yri_frac"]=ghost_yri_bp/(chunk*2*NYRI)
    return out
def one_rep(p,seed,nchunk,chunk):
    d=demography(p); gids=[d["G%d"%i].id for i in range(len(p["ghosts"]))]
    rng=np.random.default_rng(seed); agg=None
    for c in range(nchunk):
        o=one_chunk(d,p,int(rng.integers(1,2**31-1)),chunk,gids)
        if agg is None: agg={k:np.array(v,dtype=float) for k,v in o.items()}
        else:
            for k in agg: agg[k]=agg[k]+np.array(o[k],dtype=float)
    agg["ghost_yri_frac"]=agg["ghost_yri_frac"]/nchunk
    return agg
Y=lambda T,f,N=25000:{"T_g":T,"T_adm":43000.0,"f":f,"N_G":N,"scope":"yri"}
A=lambda T,f,Tadm=80000.0:{"T_g":T,"T_adm":Tadm,"f":f,"N_G":25000,"scope":"all"}
MODELS={
 "Y_T625_f0.01":{"N_anc":18500,"ghosts":[Y(625e3,0.01)]},                      # checkpoint-3 best (West Africa only)
 "A_T830_f0.005":{"N_anc":18500,"ghosts":[A(830e3,0.005)]},                    # TRACE-like all-human ghost (0.83 Ma; 0.49-1.1%)
 "A_T830_f0.01":{"N_anc":18500,"ghosts":[A(830e3,0.01)]},
 "A_T830_f0.02":{"N_anc":18500,"ghosts":[A(830e3,0.02)]},
 "A_T625_f0.01":{"N_anc":18500,"ghosts":[A(625e3,0.01)]},
 "A_T830_f0.01_adm120":{"N_anc":18500,"ghosts":[A(830e3,0.01,120000.0)]},
 "B_Y625f0.01_A830f0.005":{"N_anc":18500,"ghosts":[Y(625e3,0.01),A(830e3,0.005)]},   # both
 "B_Y625f0.005_A830f0.005":{"N_anc":18500,"ghosts":[Y(625e3,0.005),A(830e3,0.005)]},
 "N_base":{"N_anc":18500,"ghosts":[]},
 "Y_T625_f0.0025":{"N_anc":18500,"ghosts":[Y(625e3,0.0025)]},
}
if __name__=="__main__":
    model,r0,r1=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); nchunk=int(os.environ.get("NCHUNK",16)); chunk=float(os.environ.get("CHUNK",5e6))
    out=os.path.join(os.path.dirname(os.path.abspath(__file__)),"simreps",model); os.makedirs(out,exist_ok=True)
    for r in range(r0,r1):
        f=os.path.join(out,"rep%04d.npz"%r)
        if os.path.exists(f): continue
        t0=time.time(); seed=int(hashlib.md5(model.encode()).hexdigest()[:7],16)*10000+r
        o=one_rep(MODELS[model],seed,nchunk,chunk)
        np.savez(f+".tmp.npz",**o); os.replace(f+".tmp.npz",f)
        print(model,r,"%.1fs"%(time.time()-t0),{k:(round(float(v),4) if np.ndim(v)==0 else None) for k,v in o.items() if k.startswith("bp_")},o["ghost_yri_frac"].round(4),flush=True)
