# Neutral frequency-spectrum null for YRI-specific ghost tracts (msprime). UNTESTED HYPOTHESIS; toy demography.
import msprime, numpy as np, pandas as pd, json, itertools
H="/workspace/ghost-dna/highfreq/"; obs=json.load(open(H+"results/observed_spectrum.json"))
TARGET=obs["per_hap_YRIspecific_coverage"]; CALL_MB=obs["callable_Mb"]; NHAP=216
L=20_000_000; REPS=5; RHO=1.3e-8; B=1000; MINLEN=50_000; RECALL=0.5; GAP=10
rng=np.random.default_rng(7)
def sim(Ne,T,m,seed):
    d=msprime.Demography(); d.add_population(name="YRI",initial_size=Ne); d.add_population(name="GHOST",initial_size=10000)
    d.add_mass_migration(time=T,source="YRI",dest="GHOST",proportion=m)
    ts=msprime.sim_ancestry(samples={"YRI":NHAP//2},demography=d,sequence_length=L,recombination_rate=RHO,end_time=T+1,random_seed=seed)
    gpop=1; anc=np.where((ts.tables.nodes.population==gpop))[0]
    anc=anc[ts.tables.nodes.time[anc]>=T]
    e=ts.tables.link_ancestors(ts.samples(),anc)
    df=pd.DataFrame(dict(l=e.left,r=e.right,c=e.child)).sort_values(["c","l"])
    # merge abutting pieces per sample into tracts
    tr=[]
    for c,g in df.groupby("c"):
        l=g.l.values; r=g.r.values; s=l[0]; en=r[0]
        for a,b in zip(l[1:],r[1:]):
            if a<=en: en=max(en,b)
            else: tr.append((c,s,en)); s,en=a,b
        tr.append((c,s,en))
    tr=pd.DataFrame(tr,columns=["c","l","r"]); return tr
def score(tracts):
    true_cov=((tracts.r-tracts.l).sum())/(L*NHAP)
    t=tracts[(tracts.r-tracts.l)>MINLEN]; t=t[rng.random(len(t))<RECALL]
    a=np.zeros(L//B+1,np.int32); np.add.at(a,(t.l.values//B).astype(int),1); np.add.at(a,(t.r.values//B).astype(int),-1); fr=np.cumsum(a)[:L//B]/NHAP
    return true_cov,fr
def runs(mask):
    m=np.concatenate([[0],mask.astype(np.int8),[0]]); d=np.diff(m); s=np.where(d==1)[0]; e=np.where(d==-1)[0]
    if len(s)==0: return 0
    return int(1+((s[1:]-e[:-1])>GAP).sum())
rows=[]
for Ne,Tg in itertools.product([10000,20000],[1500,4300,10000]):
    m=0.02
    for it in range(2):   # calibrate detected per-hap coverage to TARGET
        frs=[];tc=[]
        for rep in range(REPS):
            t_,fr=score(sim(Ne,Tg,m,1000*it+rep+Ne+Tg)); frs.append(fr); tc.append(t_)
        cov=np.mean([f.mean() for f in frs])
        if it==0: m=min(0.5,m*TARGET/max(cov,1e-9))
    allf=np.concatenate(frs); mb=len(allf)/1000
    row=dict(Ne_YRI=Ne,pulse_gen=Tg,pulse_kya=round(Tg*29/1000),m_calibrated=round(m,4),true_per_hap_cov=round(np.mean(tc),5),detected_per_hap_cov=round(allf.mean(),5),target_cov=round(TARGET,5),sim_Mb=mb)
    for th in (0.05,0.10,0.20,0.25,0.30):
        row["frac_bins_ge_%g"%th]=float((allf>=th).mean())
        nreg=sum(runs(f>=th) for f in frs); row["regions_per_Mb_ge_%g"%th]=nreg/mb; row["expected_regions_genome_ge_%g"%th]=round(nreg/mb*CALL_MB,1)
    rows.append(row); print(row,flush=True)
out=pd.DataFrame(rows); out.to_csv(H+"results/null_msprime_neutral.csv",index=False)
o=dict(source="observed",**{"frac_bins_ge_%g"%k:v for k,v in [(float(a),b) for a,b in obs["frac_callable_bins_ge"].items()]},**{"expected_regions_genome_ge_%g"%float(k):round(v*CALL_MB,1) for k,v in obs["regions_per_callable_Mb"].items()})
print(o)
