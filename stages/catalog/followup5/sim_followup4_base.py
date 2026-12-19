#!/usr/bin/env python3
"""Follow-up 2: do structured-ancestry or long-separated ghost-group models produce 34-kb stretches as
divergent as chr10 block D (d_blk_ord >= 34.15 per 10 kb) that are Africa-only, Denisovan-matching and at
~10-15% frequency?  Same evaluation, filters and classification as catalog/followup/check2_ratio_sim.py.
Models: Ragsdale et al. 2023 (Nature 617:755) published Demes models (supplementary data MOESM4) plus a
Denisovan branch split from the Neanderthal branch at 430 ka; simple ghost-group models on the Stage Z11
demography. UNTESTED HYPOTHESIS WORK."""
import os, sys, json, time, importlib.util
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, msprime, demes
from multiprocessing import Pool

F2 = "/workspace/ghost-dna/catalog/followup3/"; FU = "/workspace/ghost-dna/catalog/followup/"
spec = importlib.util.spec_from_file_location("c2", FU + "check2_ratio_sim.py"); c2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c2)
GEN = 29; NA, NO = 1322, 2992; BLK = 5_000_000
REC = 0.68
DM = F2 + "models/demes_models/model_fits/"
T0 = time.time()

def ragsdale(name, den_split=430000):
    g = demes.load(DM + name + ".yaml")
    d = msprime.Demography.from_demes(g)
    d.add_population(name="DEN", initial_size=3000)
    d.add_population_split(time=den_split / GEN, derived=["DEN"], ancestral="Vindija")
    d.sort_events()
    return d

def ghost(split_ma, frac, mix_ka, gne=5000):
    """Stage Z11 demography + an African ghost group that splits from the human line at split_ma and
    contributes a pulse of 'frac' into the African stem at mix_ka."""
    G = lambda y: y / GEN
    d = c2.demography(0.0)
    d.add_population(name="GHOST", initial_size=gne)
    d.add_mass_migration(time=G(mix_ka * 1000), source="AFR", dest="GHOST", proportion=frac)
    d.add_population_split(time=G(split_ma * 1e6), derived=["GHOST"], ancestral="ANC")
    d.sort_events()
    return d

def ghost_both(split_ma, f_den, den_pulse_ka, f_afr, afr_pulse_ka, gne=5000):
    """Stage Z11 demography + one ghost lineage that splits from the human line (ANC) at split_ma and
    donates a pulse f_den into the Denisovan lineage at den_pulse_ka and a pulse f_afr into Africans at
    afr_pulse_ka (forward in time)."""
    G = lambda y: y / GEN
    d = c2.demography(0.0)
    d.add_population(name="GHOST", initial_size=gne)
    d.add_mass_migration(time=G(afr_pulse_ka * 1000), source="AFR", dest="GHOST", proportion=f_afr)
    if f_den > 0:
        d.add_mass_migration(time=G(den_pulse_ka * 1000), source="DEN", dest="GHOST", proportion=f_den)
    d.add_population_split(time=G(split_ma * 1e6), derived=["GHOST"], ancestral="ANC")
    d.sort_events()
    return d

def cousins(gamma=0.20, t1=290000, t2=1500000, nb=39000):
    """Cousins, Scally & Durbin 2025 structured model placed on the Stage Z11 backbone.
    Backward in time: at t1 = 290 ka a fraction gamma = 20% of the African stem moves into ancestral
    population B (constant size 39,000); the majority population A follows the digitized NA(t) from
    Fig. 4b (bottleneck ~2,000 just after the split, rising to ~24,000 toward 290 ka); A and B merge at
    t2 = 1.5 Ma. Archaics branch from A at 650 ka, as in Z11."""
    G = lambda y: y / GEN
    G2 = lambda y: y / GEN
    d = msprime.Demography()
    d.add_population(name="AFR", initial_size=15000)
    d.add_population(name="OOA", initial_size=20000, growth_rate=np.log(10) / G2(25000))
    d.add_population(name="NEA", initial_size=3000)
    d.add_population(name="DEN", initial_size=5000)
    d.add_population(name="ND", initial_size=5000)
    d.add_population(name="ANC", initial_size=15000)
    d.add_population_parameters_change(time=G2(25000), initial_size=2000, growth_rate=0, population="OOA")
    d.add_mass_migration(time=G2(60000), source="OOA", dest="AFR", proportion=1.0)
    d.add_population_split(time=G2(430000), derived=["NEA", "DEN"], ancestral="ND")
    # archaics branch off the majority population A, which stays active until the 1.5 Ma merger
    d.add_mass_migration(time=G2(650000), source="ND", dest="AFR", proportion=1.0)
    d.add_population(name="B", initial_size=nb)
    d.add_mass_migration(time=G(t1), source="AFR", dest="B", proportion=gamma)
    # digitized NA(t) of population A (years, size), steps
    steps = [(300000, 24000), (350000, 23000), (450000, 21000), (550000, 17000), (650000, 15500),
             (800000, 13500), (950000, 11000), (1100000, 8500), (1250000, 5000), (1400000, 2000)]
    for t, n in steps:
        if t < t2:
            d.add_population_parameters_change(time=G(t), initial_size=n, population="AFR")
    d.add_population_split(time=G(t2), derived=["AFR", "B"], ancestral="ANC")
    d.sort_events()
    return d

MODELS = {
    "ragsdale_continuous_migration": lambda: ragsdale("continuous_migration"),
    "ragsdale_merger_with_stem_migration": lambda: ragsdale("merger_with_stem_migration"),
    # 1. ghost donating to both Denisovans and Africans
    "ghostboth_split2Ma_den5pct_350ka_afr2pct_150ka": lambda: ghost_both(2.0, 0.05, 350, 0.02, 150),
    "ghostboth_split3Ma_den10pct_350ka_afr1pct_150ka": lambda: ghost_both(3.0, 0.10, 350, 0.01, 150),
    "ghostboth_split4Ma_den20pct_350ka_afr0.5pct_150ka": lambda: ghost_both(4.0, 0.20, 350, 0.005, 150),
    "ghostboth_split1.5Ma_den5pct_300ka_afr3pct_250ka": lambda: ghost_both(1.5, 0.05, 300, 0.03, 250),
    # 2. low-mixing scan, ghost into Africa only
    "ghost_split2Ma_mix0.1pct_200ka": lambda: ghost(2.0, 0.001, 200),
    "ghost_split2Ma_mix0.25pct_200ka": lambda: ghost(2.0, 0.0025, 200),
    "ghost_split2Ma_mix0.5pct_200ka": lambda: ghost(2.0, 0.005, 200),
    "ghost_split4Ma_mix0.1pct_200ka": lambda: ghost(4.0, 0.001, 200),
    "ghost_split4Ma_mix0.25pct_200ka": lambda: ghost(4.0, 0.0025, 200),
    "ghost_split4Ma_mix0.5pct_200ka": lambda: ghost(4.0, 0.005, 200),
    # 3. Cousins 2025 with 3x runs
    "cousins2025_structured_split1.5Ma_merge290ka_80_20": cousins,
}
RAG = {"ragsdale_continuous_migration", "ragsdale_merger_with_stem_migration", "ragsdale_single_origin"}

def samples_for(model, afr_pop="MSL"):
    if model in RAG:
        afr = afr_pop
        return [msprime.SampleSet(NA, population=afr, ploidy=1), msprime.SampleSet(NO, population="GBR", ploidy=1),
                msprime.SampleSet(1, population="DEN", time=65000 / GEN, ploidy=1),
                msprime.SampleSet(1, population="Vindija", time=122000 / GEN, ploidy=1),
                msprime.SampleSet(1, population="Vindija", time=52000 / GEN, ploidy=1),
                msprime.SampleSet(1, population="Vindija", time=80000 / GEN, ploidy=1)]
    return [msprime.SampleSet(NA, population="AFR", ploidy=1), msprime.SampleSet(NO, population="OOA", ploidy=1),
            msprime.SampleSet(1, population="DEN", time=65000 / GEN, ploidy=1),
            msprime.SampleSet(1, population="NEA", time=122000 / GEN, ploidy=1),
            msprime.SampleSet(1, population="NEA", time=52000 / GEN, ploidy=1),
            msprime.SampleSet(1, population="NEA", time=80000 / GEN, ploidy=1)]

def job(args):
    model, seed, afr_pop, rec = args if len(args) == 4 else (*args, REC)
    d = MODELS[model]()
    ts = msprime.sim_ancestry(samples=samples_for(model, afr_pop), demography=d, sequence_length=BLK,
                              recombination_rate=rec * 1e-8, random_seed=seed, ploidy=2)
    return c2.evaluate(ts, seed)

def summarize(allr, reps, nclus_hits):
    THR = 34.15
    ao = [x for x in allr if x["f_ooa"] <= 0.015]
    deep = [x for x in ao if x["deep"]]
    ext = [x for x in ao if x["dbo10"] >= THR]
    den_ext = [x for x in ext if x["type"] in ("Den", "DenLean")]
    den_ext_f = [x for x in den_ext if 0.10 <= x["f_afr"] <= 0.15]
    types = lambda L: {t: sum(1 for x in L if x["type"] == t) for t in ["Den", "DenLean", "Nea", "NeaLean", "Both", "Neither"]}
    dbo = np.array([x["dbo10"] for x in allr]) if allr else np.array([0.0])
    Mb = reps * 5.0
    per_gb = lambda n: n / Mb * 1000.0
    return {
        "reps_5Mb": reps, "Mb_simulated": Mb, "windows_evaluated": len(allr),
        "max_dbo10_any_window": round(float(dbo.max()), 2),
        "max_dbo10_africa_only": round(max([x["dbo10"] for x in ao] or [0]), 2),
        "n_deep_africa_only": len(deep), "deep_africa_only_types": types(deep),
        "n_africa_only_dbo10_ge34.15": len(ext), "types_africa_only_ge34.15": types(ext),
        "n_africa_only_den_ge34.15": len(den_ext),
        "n_africa_only_den_ge34.15_freq10to15": len(den_ext_f),
        "clusters_africa_only_den_ge34.15": nclus_hits,
        "per_window_rate_africa_only_den_ge34.15": len(den_ext) / max(1, len(allr)),
        "genomewide_expected_windows_2.8Gb": {
            "deep_africa_only_all_types": round(per_gb(len(deep)) * 2.8, 1),
            "africa_only_ge34.15_all_types": round(per_gb(len(ext)) * 2.8, 1),
            "africa_only_den_ge34.15": round(per_gb(len(den_ext)) * 2.8, 1),
            "africa_only_den_ge34.15_freq10to15": round(per_gb(len(den_ext_f)) * 2.8, 1),
            "africa_only_den_ge34.15_clusters": round(per_gb(nclus_hits) * 2.8, 1),
            "africa_only_den_deep_ge20": round(per_gb(sum(1 for x in deep if x["type"] in ("Den", "DenLean"))) * 2.8, 1),
            "africa_only_nea_deep_ge20": round(per_gb(sum(1 for x in deep if x["type"] in ("Nea", "NeaLean"))) * 2.8, 1),
            "africa_only_neither_deep_ge20": round(per_gb(sum(1 for x in deep if x["type"] == "Neither")) * 2.8, 1),
        },
        "dbo10_africa_only_quantiles": [round(float(q), 2) for q in np.percentile([x["dbo10"] for x in ao], [50, 90, 99, 100])] if ao else None,
    }

def clusters(hits_by_rep):
    n = 0
    for rep, ws in hits_by_rep.items():
        ws = sorted(ws); prev = None
        for w in ws:
            if prev is None or w - prev > 2: n += 1
            prev = w
    return n

if __name__ == "__main__":
    reps = int(sys.argv[1]); models = sys.argv[2].split(",") if len(sys.argv) > 2 else list(MODELS)
    afr_pop = sys.argv[3] if len(sys.argv) > 3 else "MSL"
    rec = float(sys.argv[4]) if len(sys.argv) > 4 else REC
    tag = ("" if afr_pop == "MSL" else "_" + afr_pop) + ("" if len(sys.argv) <= 4 else "_r" + sys.argv[4])
    outfn = F2 + "results/sim_followup3%s.json" % tag
    os.makedirs(F2 + "results", exist_ok=True)
    out = json.load(open(outfn)) if os.path.exists(outfn) else {}
    for mi, model in enumerate(models):
        jobs = [(model, 5000 + 37 * i + 100003 * mi + int(rec * 1000) * 7919, afr_pop, rec) for i in range(reps)]
        allr = []; hits = {}
        with Pool(4) as p:
            for ri, rr in enumerate(p.imap(job, jobs)):
                for x in rr: x["rep"] = ri
                allr.extend(rr)
                hits[ri] = [x["w"] for x in rr if x["f_ooa"] <= 0.015 and x["dbo10"] >= 34.15 and x["type"] in ("Den", "DenLean")]
        key = model
        out[key] = summarize(allr, reps, clusters(hits))
        out[key]["africa_sample_pop"] = afr_pop if model in RAG else "AFR"
        out[key]["hit_windows_ge34.15_africa_only"] = [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()} for x in allr if x["f_ooa"] <= 0.015 and x["dbo10"] >= 34.15]
        out[key]["deep_windows"] = [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()} for x in allr if x["deep"]]
        print(key, json.dumps({k: v for k, v in out[key].items() if k not in ("hit_windows_ge34.15_africa_only", "deep_windows")}), "%.0fs" % (time.time() - T0), flush=True)
        json.dump(out, open(outfn, "w"), indent=1)
