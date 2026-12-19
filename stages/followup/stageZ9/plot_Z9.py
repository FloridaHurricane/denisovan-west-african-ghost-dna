# Stage Z9 summary 3-panel plot v2 (UNTESTED HYPOTHESIS; no probability scores; plain English)
import json, gzip, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

Z9 = "/workspace/ghost-dna/followup/stageZ9/"
Z6 = "/workspace/ghost-dna/followup/stageZ6/"
OUT = "/workspace/ghost-dna/followup/plots/stageZ9_loose_ends.png"

z6_rows = json.load(open(Z6 + "results/baseline_40.json"))
z9_rows = [json.loads(l) for l in open(Z9 + "results/baseline_360.jsonl") if l.strip()]
z9_ok = [r for r in z9_rows if r.get("status") == "ok"]

def load_iv(fn):
    iv = {}
    with gzip.open(fn, "rt") as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) > 3 and t[1].startswith("chr") and t[1][3:] in {str(i) for i in range(1,23)}:
                iv.setdefault(t[1][3:], []).append((int(t[2]), int(t[3])))
    return {c: np.array(sorted(v)) for c, v in iv.items()}
def ov(iv, ch, b, e):
    a = iv.get(ch)
    if a is None: return False
    return bool(np.any((a[:,0] < e) & (a[:,1] > b)))

sd = load_iv(Z9 + "scratch/genomicSuperDups.txt.gz")
gp = load_iv(Z9 + "scratch/gap.txt.gz")
z6_clean = [r for r in z6_rows if not (ov(sd, r["ch"], r["b38"], r["e38"]) or ov(gp, r["ch"], r["b38"], r["e38"]))]
all_clean = z6_clean + z9_ok
aden_ma = np.array([r["t_ADen_cal"] / 1000.0 for r in all_clean])

c2 = json.load(open(Z9 + "results/check2_ancient_africa.json"))
z1_samples = [
    {"label": "Ballito Bay A (S. Africa, 1.9k BP) [Z1]", "age": 1888, "frac": 98.6, "reads": "357/362 safe", "carrier": "2 copies"},
    {"label": "Ballito Bay B (S. Africa, 2.0k BP) [Z1]", "age": 2037, "frac": 3.4, "reads": "1/29 safe", "carrier": "none"},
    {"label": "Eland Cave (S. Africa, 0.5k BP) [Z1]", "age": 491, "frac": 0.0, "reads": "0/287 safe", "carrier": "none"},
    {"label": "Newcastle (S. Africa, 0.4k BP) [Z1]", "age": 435, "frac": 0.6, "reads": "2/353 safe", "carrier": "none"},
    {"label": "Mfongosi (S. Africa, 0.4k BP) [Z1]", "age": 390, "frac": 0.0, "reads": "0/219 safe", "carrier": "none"},
]
z9_map = {
    "ShumLaka_I10871": ("Shum Laka I10871 (Cameroon, 7.9k BP)", 7913),
    "ShumLaka_I10872": ("Shum Laka I10872 (Cameroon, 7.8k BP)", 7771),
    "Morocco_oub002":  ("Ifri Ouberrid (Morocco, 7.6k BP)", 7569),
    "Morocco_ktg005":  ("Kaf Taht el-Ghar (Morocco, 7.4k BP)", 7368),
    "Kisese_I8821":    ("Kisese II I8821 (Tanzania, 7.1k BP)", 7070),
    "Morocco_skh001":  ("Skhirat-Rouazi (Morocco, 6.4k BP)", 6355),
    "Mota_I5950":      ("Mota I5950 WGS (Ethiopia, 4.5k BP)", 4470),
    "ShumLaka_I10874": ("Shum Laka I10874 (Cameroon, 3.1k BP)", 3135),
    "ShumLaka_I10873": ("Shum Laka I10873 (Cameroon, 3.1k BP)", 3097),
    "Tunisia_R11746":  ("Kerkouene Punic (Tunisia, 2.5k BP)", 2485),
    "Skog_I9028":      ("South Africa I9028 (S. Africa, 2.0k BP)", 2000),
    "Skog_I9133":      ("South Africa I9133 (S. Africa, 2.0k BP)", 2000),
    "Skog_I9134":      ("South Africa I9134 (S. Africa, 1.2k BP)", 1200),
    "Champagne_cha001":("Champagne Castle (S. Africa, 0.4k BP)", 355),
}
afr_rows = list(z1_samples)
for r in c2:
    if r.get("status") != "ok" or r["id"] not in z9_map: continue
    lbl, age = z9_map[r["id"]]
    tv_tot = r["d_reads_tv"] + r["ord_reads_tv"]
    all_tot = r["d_reads_all"] + r["ord_reads_all"]
    if tv_tot >= 10:
        frac = r["d_frac_tv"]; rtxt = f"{r['d_reads_tv']}/{tv_tot} safe"
    else:
        frac = r["d_frac_all"]; rtxt = f"{r['d_reads_all']}/{all_tot} all"
    car = "1 copy" if "D (" in r["call"] else "none"
    afr_rows.append({"label": lbl, "age": age, "frac": frac, "reads": rtxt, "carrier": car})
afr_rows.sort(key=lambda x: x["age"])

plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
fig = plt.figure(figsize=(18.2, 9.6), dpi=180, facecolor="white")
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], width_ratios=[1.05, 1.05], hspace=0.40, wspace=0.58, left=0.055, right=0.98, top=0.88, bottom=0.08)

fig.suptitle("Stage Z9: Closing the Three Loose Ends on the Chromosome 10 Stretch (Untested Hypothesis)", fontsize=15.5, fontweight="bold", y=0.96)
fig.text(0.5, 0.922, "Open data only: gnomAD HGDP+1KG, Ensembl EPO apes, MPI-EVA archaic genomes, and ENA ancient African BAMs (hg19 chr10:66.42-66.46 Mb)", ha="center", fontsize=10, color="#444444")

# Panel A (top-left)
ax1 = fig.add_subplot(gs[0, 0])
bins = np.linspace(0, 6.5, 34)
ax1.hist(aden_ma, bins=bins, color="#5B8FB9", alpha=0.82, edgecolor="white", linewidth=0.6, label="362 random 34.3-kb windows (African vs. Denisovan)")
ax1.axvline(np.median(aden_ma), color="#1F4E79", linestyle="--", linewidth=1.4, label=f"Median: {np.median(aden_ma):.2f}M yrs")
ax1.axvline(np.percentile(aden_ma, 95), color="#E67E22", linestyle=":", linewidth=1.6, label=f"95th pct: {np.percentile(aden_ma, 95):.2f}M yrs")
ax1.axvline(5.47, color="#C0392B", linewidth=2.6, label="Chr10 stretch: 5.31-5.47M yrs (Rank #2 / 363)")
ax1.axvspan(5.31, 5.47, color="#C0392B", alpha=0.18)
ax1.annotate("Chr10 stretch\n5.31-5.47M yrs\n(#2 of 363; top 0.3%)", xy=(5.35, 29), xytext=(3.15, 34),
             arrowprops=dict(arrowstyle="->", color="#C0392B", lw=1.6),
             fontsize=9.0, fontweight="bold", color="#C0392B",
             bbox=dict(boxstyle="round,pad=0.3", fc="#FDEDEC", ec="#C0392B", lw=1))
ax1.annotate("1 random window >=4M\n(TNFRSF10D, 6.11M)", xy=(6.11, 2), xytext=(3.85, 13),
             arrowprops=dict(arrowstyle="->", color="#555555", lw=1.0),
             fontsize=8.2, color="#333333")
ax1.set_title("Check 1: How unusual is the 4-5M year split? (362 random stretches)", fontsize=11, fontweight="bold", pad=8)
ax1.set_xlabel("Estimated split age: African vs. Altai Denisovan (millions of years)", fontsize=9.5)
ax1.set_ylabel("Number of random stretches", fontsize=9.5)
ax1.set_xlim(0, 6.6)
ax1.set_ylim(0, 74)
ax1.legend(loc="upper right", fontsize=7.9, frameon=True, facecolor="white", framealpha=0.96)

# Panel C (bottom-left)
ax3 = fig.add_subplot(gs[1, 0])
cats = ["Share odd D+Denisovan\nnew mutations (of 17)", "Share ordinary African\nnew mutations (of 28)", "Carry D at the 83\nD-tagging sites (of 83)"]
vin_v = [0, 27, 0]
alt_v = [0, 27, 0]
chag_v = [0, 27, 0]
den_v = [17, 0, 81]
x = np.arange(len(cats))
w = 0.19
ax3.bar(x - 1.5*w, vin_v, w, color="#4A6FA5", label="Vindija Neanderthal (~52k BP)")
ax3.bar(x - 0.5*w, alt_v, w, color="#6B9AC4", label="Altai Neanderthal (~122k BP)")
ax3.bar(x + 0.5*w, chag_v, w, color="#1B4965", label="Chagyrskaya Neanderthal (~80k BP, NEW)")
ax3.bar(x + 1.5*w, den_v, w, color="#C0392B", label="Altai Denisovan (~65k BP)")
for i, vals in enumerate(zip(vin_v, alt_v, chag_v, den_v)):
    for j, v in enumerate(vals):
        ax3.text(x[i] + (j - 1.5)*w, v + 1.5, str(v), ha="center", va="bottom", fontsize=8.3, fontweight="bold" if j in (2,3) else "normal")
ax3.set_xticks(x)
ax3.set_xticklabels(cats, fontsize=9.0)
ax3.set_ylabel("Count of matching DNA sites", fontsize=9.5)
ax3.set_ylim(0, 96)
ax3.set_title("Check 3: All three Neanderthals carry 100% ordinary DNA (0% D)", fontsize=11, fontweight="bold", pad=8)
ax3.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white")
ax3.text(0.02, 0.54, "Chagyrskaya (28x BAM):\n• 83/83 markers ordinary\n• 0/829 damage-safe reads = D\n• 0/17 D+Den new mutations",
         transform=ax3.transAxes, fontsize=8.5, bbox=dict(boxstyle="round,pad=0.35", fc="#F4F6F7", ec="#BDC3C7"))

# Panel B (right column spanning both rows)
ax2 = fig.add_subplot(gs[:, 1])
y = np.arange(len(afr_rows))
colors = ["#C0392B" if r["carrier"] == "2 copies" else ("#E67E22" if r["carrier"] == "1 copy" else "#7F8C8D") for r in afr_rows]
ax2.barh(y, [r["frac"] for r in afr_rows], color=colors, height=0.68, edgecolor="white", linewidth=0.5)
ax2.set_yticks(y)
ax2.set_yticklabels([r["label"] for r in afr_rows], fontsize=8.5)
ax2.set_xlabel("% of DNA reads matching the odd chr10 D version", fontsize=9.5)
ax2.set_xlim(0, 148)
ax2.axvline(50, color="#E67E22", linestyle=":", linewidth=1.0, alpha=0.6)
ax2.set_title("Check 2: Ancient Africans at chr10 D (19 readable genomes, oldest at top)", fontsize=11, fontweight="bold", pad=8)
for i, r in enumerate(afr_rows):
    tag = f"{r['frac']:.1f}% ({r['reads']})"
    if r["carrier"] != "none":
        tag += f"  [{r['carrier'].upper()}]"
    ax2.text(r["frac"] + 1.8, i, tag, va="center", ha="left", fontsize=7.9,
             fontweight="bold" if r["carrier"] != "none" else "normal",
             color="#922B21" if r["carrier"] == "2 copies" else ("#AF601A" if r["carrier"] == "1 copy" else "#444444"))

# Place legend in the clean open space on the right around rows 7-11 (all ~0% bars!)
ax2.legend(handles=[
    Patch(facecolor="#C0392B", label="Carries D on both copies (1)"),
    Patch(facecolor="#E67E22", label="Carries D on one copy (4 NEW)"),
    Patch(facecolor="#7F8C8D", label="Ordinary only / no D (14)"),
], loc="center right", bbox_to_anchor=(0.99, 0.56), fontsize=8.3, frameon=True, facecolor="white", framealpha=0.95)

plt.savefig(OUT, dpi=180)
print("Saved", OUT)
