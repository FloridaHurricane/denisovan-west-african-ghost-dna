### 1. Do the conclusions follow from the numbers?

* **Shared deep clades predate the human–Neanderthal split: Mostly yes, with a caveat.** Both TRACE `shared_all6` ($A=+0.23$, $N_{\text{out}}/N_H=1.66$) and random shared scan windows ($+0.20$, $1.41$) clearly exceed the no-ghost ($-0.07$, $0.71$) and 450 ka ($0.00$, $0.72$) simulations, aligning with a >1 Ma split. However, because random shared scan windows look nearly identical to TRACE tracts ($+0.20$ vs $+0.23$), this test is detecting a genome-wide deep-coalescence signal rather than something uniquely diagnostic of TRACE calls.
* **Africa-private clades are even more outgroup-like and argue against a ~450 ka ghost: Directionally yes, quantitatively premature.** The jump to $A=+0.60$, $N_{\text{out}}/N_H=3.49$, and $\pi_{\min}/d_{XY}=0.07$ is clearly opposite to the 450 ka post-Neanderthal model ($A=+0.11$, $N_{\text{out}}/N_H=0.99$). Treating this as evidence for a >1.5 Ma pulse-like ghost, however, outruns the controls (see §2).
* **"Two separate sources not demonstrated": Appropriately cautious and follows.** Every single-source model *already* produces higher $A$ and $N_{\text{out}}/N_H$ in private than shared windows—mainly because the Africa-private filter strips out Eurasian-shared Neanderthal back-to-Africa tracts (dropping Vindija–minor sharing from 25–38% to 14–29%) and selects for rarer minor clades (older major-clade $T_{\text{MRCA}}$).
* **Mandenka $\neq$ sample-size noise: Plausible, but unaudited here.** The underlying Mandenka metric isn't shown, though the paired unit-bootstrap agreement makes pure sample-size noise unlikely.

---

### 2. Most likely artifacts and flaws (especially Africa-private $N_{\text{out}}/N_H = 3.49$ vs max $1.68$ in sims)

Recall that for an outgroup minor clade, $N_{\text{out}}/N_H \approx (T_{\text{MRCA}} - T_{\text{HN}}) / (T_{\text{HN}} - T_{\text{maj}})$. Anything that **inflates $N_{\text{out}}$**, **shrinks $T_{\text{HN}} - T_{\text{maj}}$**, or **clusters non-independent windows** will blow up this ratio:

1. **Unchecked genomic clustering / non-independence (high priority).** The 60 Mb scan is only 60 1-Mb blocks sliced into 50-kb windows (20 windows/block). A handful of large LD blocks—polymorphic African inversions, ancient balancing-selection loci where one clade was lost in the Out-of-Africa bottleneck, or a few very long tracts—can contribute many correlated windows to the 150 (q50) or 32 (q90) private windows, skewing both the mean and the CIs. No 1-Mb block-jackknife is reported.
2. **Baseline demography & unmodelled human$\to$Neanderthal gene flow (explains the global upward shift).** Real $N_{\text{out}}/N_H$ is *already* 25–50% higher than the 1.5 Ma simulation even in *shared* windows ($1.41$–$1.66$ vs $1.12$). Two unmodelled effects directly shrink $N_H$:
   * **Early modern-human-to-Neanderthal gene flow** (~200–250 ka; magnitude **debated**, roughly 3–10% of Vindija): wherever Vindija carries an introgressed modern-human (major-clade) haplotype, effective $T_{\text{HN}}$ collapses toward $T_{\text{maj}}$, driving $N_H \to 0$ and inflating $N_{\text{out}}/N_H$.
   * **Unfitted African $N_e$ / $T_{\text{HN}}$:** Only one parameter set per model was run. A larger real African $N_e$ (older $T_{\text{maj}}$) or slightly younger $T_{\text{HN}}$ shrinks the denominator $T_{\text{HN}} - T_{\text{maj}}$.
3. **Asymmetric EPO mispolarization under extreme-$d_{XY}$ ascertainment.** For a pulse-like minor clade ($\pi_{\min}/d_{XY}=0.07$), the minor stem branch is much longer than the major post-$T_{\text{HN}}$ branch ($N_H$). Flipping ancestral/derived on a minor-branch mutation (`maj=anc, min=der, Vin=anc`) turns it directly into an **$N_{\text{out}}$** site (`maj=der, min=anc, Vin=der`), whereas flipping $N_H$ creates $N_{\text{in}}$. Selecting the deepest sub-window (max $d_{XY}$) enriches for locally hypermutable regions or alignment quirks where EPO error exceeds the ~1% genome-wide baseline.
4. **Unannotated African structural variants and 1KG phase 3 calling bias.** hg19 `genomicSuperDups` misses many polymorphic Africa-private CNVs, inversions, and paralogous gene-conversion tracts that mimic deep, low-$\pi_{\min}$ clades. Separately, low-coverage (~7×) LD-imputed 1KG phase 3 data undercalls singletons on rare African haplotypes, artificially depressing $\pi_{\min}/d_{XY}$ and making structured clades look more "pulse-like" than they are.
5. **Model-space gaps and pipeline verification.** Neither a >1.5 Ma Africa-private ghost nor a two-source model was simulated, and no second archaic (Denisova) was checked. Given the prior `arch -> 2 - arch` bug, you should also verify that missing Vindija genotypes were excluded *before* flipping and that reference-allele mapping bias at divergent Africa-private haplotypes (where hg19 almost always carries the major allele) isn't subtly inflating Vindija–major sharing.

---

### 3. Does this make "two separate sources" more or less likely, and how much?

* **Specific "young (~450 ka) West-Africa-only ghost": Moderately *less* likely** (roughly a 2–3× nudge against a post-Neanderthal split, assuming the $A=+0.60$ polarity survives block-jackknifing and polarization checks).
* **Generic "two separate deep sources" vs "one deep all-human/pan-African source": Essentially unchanged (~1×, inconclusive).** Because single-source models already produce the private > shared pattern and the real-vs-sim gap ($3.49$ vs $1.68$) has several plausible non-ghost contributors (§2), this does not meaningfully shift the odds toward two separate archaic sources.
* **Debated:** Whether the Durvasula & Sankararaman (2020) signal requires an archaic ghost at all—versus deep pan-African population structure / weakly structured stem (Ragsdale et al. 2023) or an all-human deep split (Cousins et al. 2025)—remains actively **debated**.

---

### 4. Single most informative next check (free, < 3 GB open data)

**Stratify the 150 "Africa-private" windows by pan-African vs. West-Africa-only distribution using 1KG East Africans (LWK) + open HGDP/SGDP San and Mbuti** (streaming *only* the ~150 kept 10-kb windows, i.e., 1.5 Mb total via `tabix`/HTTP range requests: **< 50 MB**; run a 0-byte 1-Mb block jackknife on the existing results at the same time).

* **Why this is the highest-leverage check:** Right now, "Africa-private" just means `<1% in EUR+EAS`. That conflates (a) genuinely **West-Africa-specific** clades with (b) **pan-African** deep clades (shared with San, Mbuti, or LWK) that merely drifted out during the OOA bottleneck.
* **Clear falsification:**
  * If the $A \approx +0.60$, $N_{\text{out}}/N_H \approx 3.5$ signal lives in clades **shared with San/Mbuti/LWK**, it is pan-African deep ancestry (not a West-Africa-only second source), immediately collapsing the two-source interpretation of these windows.
  * If the extreme signal is concentrated specifically in **West-Africa-private** clades (absent in San/Mbuti/LWK) *and* survives a 1-Mb block jackknife, you have a genuine, localized target worth testing with Denisova (~250 MB via `tabix` on the kept windows) to rule out Vindija/human-to-Neanderthal artifacts.