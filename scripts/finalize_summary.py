#!/usr/bin/env python3
"""GD-78: finalise mystery_134_table.tsv and summary_mystery_134.json. UNTESTED HYPOTHESIS WORK."""
import csv, json, numpy as np
from scipy import stats
O = "/workspace/ghost-dna/catalog/mystery_134/"
t = list(csv.DictReader(open(O + "mystery_134_table.tsv"), delimiter="\t"))
p = {x["id"]: x for x in csv.DictReader(open(O + "scratch/nonafrican_private_diag.tsv"), delimiter="\t")}
st = json.load(open(O + "scratch/stats_mystery_134.json"))
for r in t:
    q = p[r["id"]]
    r["n_diag_africa_private"] = q["n_diag_africa_private"]; r["frac_diag_africa_private"] = q["frac_diag_africa_private"]
    r["marker_letters_mostly_shared_outside_africa"] = float(q["frac_diag_africa_private"]) < 0.5
    for g in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID"):
        r["private_diag_carriers_%s" % g] = q["private_carriers_%s" % g]
    r["private_diag_carrier_rule_recovers_deep_haps"] = q["private_recover"]
fields = list(t[0])
with open(O + "mystery_134_table.tsv", "w") as fh:
    wr = csv.DictWriter(fh, fieldnames=fields, delimiter="\t"); wr.writeheader(); wr.writerows(t)

def share(cat):
    R = [x for x in p.values() if x["cat"] == cat]
    ok = [x for x in R if x["private_carriers_EUR"] != ""]
    e = np.array([int(x["private_carriers_EUR"]) + int(x["private_carriers_EAS"]) + int(x["private_carriers_SAS"]) for x in ok])
    fr = np.array([float(x["frac_diag_africa_private"]) for x in R])
    return dict(n=len(R), n_scoreable_private_diag_ge5=len(ok), unscoreable=[x["id"] for x in R if x["private_carriers_EUR"] == ""],
        n_marker_letters_mostly_shared_outside_africa=int((fr < 0.5).sum()), median_frac_diag_africa_private=round(float(np.median(fr)), 3),
        EUR_EAS_SAS_any_carrier=int((e >= 1).sum()), EUR_EAS_SAS_2plus_carriers=int((e >= 2).sum()),
        EUR_EAS_SAS_2plus_list=[(x["id"][16:] if x["id"] != "CTRL_MUC7" else x["id"], int(v)) for x, v in zip(ok, e) if v >= 2],
        by_group={g: dict(any=int(sum(int(x["private_carriers_" + g]) >= 1 for x in ok)), two_plus=int(sum(int(x["private_carriers_" + g]) >= 2 for x in ok))) for g in ("EUR", "EAS", "SAS", "AMR", "OCN", "MID")},
        median_recovery_of_deep_haps=round(float(np.median([float(x["private_recover"]) for x in ok])), 3))
sm = share("neither"); sd = share("Denisovan-looking")
def fisher(k1, n1, k2, n2):
    odd, pv = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]])
    return dict(mystery="%d/%d" % (k1, n1), denisovan_looking="%d/%d" % (k2, n2), odds_ratio=round(float(odd), 3), p=round(float(pv), 4))
st["nonAfrican_sharing_africa_private_diagnostic_sites"] = dict(mystery_134=sm, denisovan_looking_34=sd,
    test_2plus_carriers_EUR_EAS_SAS=fisher(sm["EUR_EAS_SAS_2plus_carriers"], sm["n_scoreable_private_diag_ge5"], sd["EUR_EAS_SAS_2plus_carriers"], sd["n_scoreable_private_diag_ge5"]),
    test_marker_letters_mostly_shared_outside_africa=fisher(sm["n_marker_letters_mostly_shared_outside_africa"], sm["n"], sd["n_marker_letters_mostly_shared_outside_africa"], sd["n"]),
    note="Carrier = haplotype matching the deep-copy letter at >=70% of diagnostic sites (rule of denisovan_origin/analyze_step3_step4.py). Diagnostic sites restricted to those where the deep letter is in <=1% of EUR/EAS/SAS haplotypes (Africa-private), because at some 'neither' stretches many deep-vs-ordinary marker letters are also common outside Africa, which made the plain rule over-call non-African carriers. Stretches with <5 Africa-private diagnostic sites cannot be scored this way. AMR (1000 Genomes admixed Americans) carries African-ancestry segments, so AMR carriers are not counted as non-African sharing. The plain-rule counts are kept in the table (carriers_EUR etc.) for reference.")
# subset: mystery stretches whose marker letters are mostly shared outside Africa vs the rest
low = np.array([r["marker_letters_mostly_shared_outside_africa"] in (True, "True") for r in t])
def cmp(a, b):
    u, pv = stats.mannwhitneyu(a, b); return dict(n_a=int(len(a)), n_b=int(len(b)), median_a=round(float(np.median(a)), 4), median_b=round(float(np.median(b)), 4), mannwhitney_p=round(float(pv), 4))
sub = {}
for k in ("length_kb", "length_age_years_pyrho", "depth_age_chimpcal_Ma", "freq_deep_all_african"):
    v = np.array([float(r[k]) for r in t]); sub[k] = cmp(v[low], v[~low])
st["mystery_subset_marker_letters_mostly_shared_outside_africa_vs_rest"] = sub
json.dump(st, open(O + "summary_mystery_134.json", "w"), indent=1)
print(json.dumps(st["nonAfrican_sharing_africa_private_diagnostic_sites"], indent=1)); print(json.dumps(sub, indent=1))
