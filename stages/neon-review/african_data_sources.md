Note on genome builds: **Altai Denisova is on hg19/GRCh37**, while **HGDP (2020) and gnomAD HGDP+1KG (2024) are on hg38/GRCh38**. You will need to lift over coordinates (e.g., via `bcftools +liftover` or UCSC chain files) if comparing them directly.

---

### 1. High-Coverage Altai Denisovan (Meyer et al. 2012)

MPI-EVA hosts both the original 2012 calls and the cleaner 2017 re-called VCFs (Prüfer et al. 2017, `snpAD`, generally preferred for population genetics).

* **Recommended (2017 re-called, per-chromosome VCF + `.tbi`):**
  * Base URL: `http://ftp.eva.mpg.de/neandertal/Vindija/VCF/Denisova/`
  * Pattern: `chr{1..22}_mq25_mapab100.vcf.gz` (and `.tbi`)
* **Original (Meyer et al. 2012):**
  * Base URL: `http://cdna.eva.mpg.de/denisova/VCF/hg19_1000g/`
  * Pattern: `T_hg19_1000g.chr{1..22,X}.mod.vcf.gz` (and `.tbi`)
* **Genome build:** `hg19` / `GRCh37` (no official EVA hg38 VCF).
* **License/terms:** Open academic/research use (MPI-EVA; cite Meyer et al. 2012 / Prüfer et al. 2017).
* **Sample ID:** `DenisovaPinky` (2017 re-called) or `Denisova` (2012).
* **Verify:** Check whether `https://` works or if you must use `http://` for `eva.mpg.de`, and confirm exact filenames via directory listing (`curl -s <base_url>`).

---

### 2. San, Mbuti, and Biaka Genotypes

#### Option A: HGDP (Bergström et al. 2020) — Easiest for direct `bcftools` HTTP streaming
* **Base URL:** `https://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/`
  * Mirror (IGSR/EBI): `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGDP/release/20190516/` *(verify exact mirror path if Sanger is slow)*
* **Pattern:** `hgdp_wgs.20190516.full.chr{1..22,X,Y}.vcf.gz` (with `.tbi`)
* **Metadata file (in same directory):** `hgdp_wgs.20190516.metadata.txt`
* **Genome build:** `GRCh38` / `hg38`.
* **License/terms:** Open access (Fort Lauderdale / Toronto principles; cite Bergström et al. 2020).
* **Sample IDs** *(subset—pull the full list from the metadata file above)*:
  * **San (6 total):** `HGDP00987`, `HGDP00991`, `HGDP00992`, `HGDP01029`, `HGDP01032`, `HGDP01036`
  * **Mbuti (13 total):** e.g., `HGDP00449`, `HGDP00456`, `HGDP00462`, `HGDP00471`, `HGDP00474`, `HGDP00476`, `HGDP01081`
  * **Biaka (22 total):** e.g., `HGDP00457`, `HGDP00460`, `HGDP00461`, `HGDP00467`, `HGDP00472`, `HGDP00473`, `HGDP00479`

#### Option B: gnomAD HGDP+1KG (Koenig et al. 2024) — Google Cloud Public Bucket
* **Base URL:** `https://storage.googleapis.com/gcp-public-data--gnomad/resources/hgdp_1kg/phased_haplotypes_v2/`
* **Pattern:** `hgdp1kgp_chr{1..22}.filtered.SNV_INDEL.phased.shapeit5.bcf` (with `.csi`)
* **Genome build:** `GRCh38` / `hg38`.
* **License/terms:** Open data (gnomAD terms; cite Koenig et al. 2024).
* **Sample IDs:** Same `HGDP00xxx` IDs as Option A.
* **Verify:** GCS paths in `gcp-public-data--gnomad` occasionally shift between `v1`/`v2` subdirectories; verify the exact filenames via the public GCS JSON API:
  ```bash
  curl -s "https://storage.googleapis.com/storage/v1/b/gcp-public-data--gnomad/o?prefix=resources/hgdp_1kg/" | grep -o '"name": "[^"]*"' | head -n 30
  ```

---

### Quick Streaming Tip (for <5 GB disk)
When using `bcftools view -r chr21:1000000-2000000 <URL>`, `htslib` downloads the `.tbi`/`.csi` index into your current working directory. Clean up cached `.tbi`/`.csi` files periodically if you query many chromosomes.