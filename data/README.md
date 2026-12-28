# Dataset: GSE91061

Raw bulk RNA-seq counts and sample metadata from **Riaz et al. (Cell, 2017)** profiling melanoma tumor biopsies collected before and during anti-PD-1 (nivolumab) immunotherapy.

- **GEO Accession:** [GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061)
- **Cohort:** 109 human melanoma RNA-seq samples (51 pre-treatment, 58 on-treatment across 65 patients)
- **Raw Data Policy:** Files in `data/raw/` are excluded from Git via `.gitignore`.

## How to Download
Place both files from the GEO page above into `data/raw/`:
1. `GSE91061_BMS038109Sample.hg19KnownGene.raw.csv.gz` *(Supplementary file — raw integer counts)*
2. `GSE91061_series_matrix.txt.gz` *(Download family → Series Matrix File(s) — clinical/sample metadata)*

# Bulk RNA-seq Differential Expression & Pathway Analysis (Anti-PD-1 Melanoma)

Paired bulk RNA-seq pipeline analyzing transcriptional changes during anti-PD-1 (nivolumab) immune checkpoint blockade in human melanoma (**GSE91061**, *Riaz et al., Cell 2017*), implemented in Python with `PyDESeq2` and preranked GSEA.

---

## Dataset & Pipeline Summary

- **Dataset:** [GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061) — 109 human melanoma biopsies (51 pre-treatment, 58 on-treatment; 22,187 genes; sequencing depth 27.4M–63.9M reads/sample, median 37.9M).
- **QC & Filtering:** Retained **19,275 / 22,187** genes with ≥10 reads in ≥5 samples. Exploratory `log2(CPM + 1)` normalization was used strictly for PCA and heatmap visualization; raw integer counts were kept for `PyDESeq2`.
- **Statistical Design:** Paired `PyDESeq2` (`v0.7.0`) Wald test comparing `On vs Pre` across **43 paired patients (86 biopsies: 43 Pre, 43 On)** using `design="~patient + visit"` with Benjamini-Hochberg FDR correction (`padj`).
- **Gene Annotation & Enrichment:** Mapped **19,183 / 19,275 (99.5%)** Entrez Gene IDs to HGNC symbols via the MyGene.info API, followed by preranked GSEA (`gseapy`, `MSigDB_Hallmark_2020`, 1,000 permutations) on all 19,183 mapped genes ranked by Wald statistic.

---

## Key Results

- **Baseline patient variation motivates paired modeling:** In exploratory PCA, biopsies from the same patient clustered far more closely together than treatment groups (e.g., `Pt48_Pre`/`Pt48_On` at `PC1 ≈ +93 to +100` vs. `Pt38_Pre`/`Pt38_On` at `PC1 ≈ -17`). Modeling `~patient + visit` controls for patient-specific baseline variation.
- **Differential Expression (`On vs Pre`):**
  - **Strict cutoff (`padj < 0.05`, `|log2FC| >= 1.0`):** **5 upregulated, 0 downregulated** genes — **`PDCD1`** (`log2FC = +1.23`, `padj = 0.0022`), **`CXCL9`** (`+1.19`, `0.0022`), **`GZMH`** (`+1.22`, `0.013`), **`PRF1`** (`+1.04`, `0.024`), and **`ACOD1`** (`+1.78`, `0.049`; low expression `baseMean = 19.3`).
  - **FDR-only thresholds:** **5** genes at `padj < 0.05`; **23** genes at `padj < 0.10`.
  - **Near-threshold immune signal:** Additional cytotoxic, chemokine, and checkpoint genes (`IFNG`, `IL32`, `CXCR6`, `GZMA`, `GBP5`, `CCL4`, `TOX2`, `LAG3`) sit just outside the strict cutoff (`padj = 0.060–0.071`, `log2FC = +0.73 to +1.29`) in the same coordinated upward direction.
- **Pathway Enrichment (Preranked GSEA, `MSigDB_Hallmark_2020`):**
  - **35** Hallmark gene sets enriched at `FDR q-val < 0.05`.
  - **Top upregulated (On-treatment):** *Interferon Gamma Response* (`NES = +3.49`, `FDR < 0.001`; leading edge includes `CXCL9`, `GZMA`, `IRF1`, `CD274`), *Allograft Rejection* (`+3.26`, `< 0.001`), *Inflammatory Response* (`+3.14`, `< 0.001`), *Interferon Alpha Response* (`+3.07`, `< 0.001`), and *TNF-alpha Signaling via NF-kB* (`+3.06`, `< 0.001`).
  - **Top downregulated (On-treatment):** *Myc Targets V1* (`NES = -3.23`, `FDR < 0.001`), *E2F Targets* (`-2.92`, `< 0.001`), *Myc Targets V2* (`-2.76`, `< 0.001`), and *G2-M Checkpoint* (`-2.34`, `< 0.001`).
  - *Note: `FDR < 0.001` corresponds to `FDR q-val = 0.0` reported by `gseapy` under 1,000 permutations.*

### Key Takeaways
Upregulation of T-cell effector/checkpoint markers (`PDCD1`, `CXCL9`, `GZMH`, `PRF1`) and IFN-γ / inflammatory pathways (including leading-edge `CD274`/PD-L1), paired with broad suppression of MYC and E2F/G2-M proliferation signatures, reflects anti-PD-1–associated immune infiltration and tumor remodeling—demonstrating how preranked GSEA recovers strong pathway-level biology even when a pooled cohort limits single-gene DE hits.

### Figures

#### Exploratory PCA
![PCA of top 500 variable genes](figures/pca_plot.png)
![PCA colored by tissue site](figures/pca_by_tissue.png)
![PCA colored by clinical response](figures/pca_by_response.png)

#### Differential Expression (`On vs Pre`)
![Volcano plot of paired On vs Pre comparison](figures/volcano_plot.png)
![Top 30 genes heatmap ordered by Pre and On](figures/deg_heatmap.png)

#### Pathway Enrichment (Preranked GSEA)
![Top 15 Hallmark pathways](figures/gsea_hallmark.png)

---

## Limitations & Next Steps

- **Pooled treatment effect:** Analyzing all 43 paired patients together combines clinical responders and non-responders, which widens variance and attenuates the average on-treatment fold change (explaining why only 5 genes cleared the strict `padj < 0.05` & `|log2FC| >= 1.0` cutoff).
- **Low-count variance:** `ACOD1` exhibits low average expression (`baseMean = 19.3`), so its point estimate (`log2FC = +1.78`) carries higher uncertainty (`lfcSE = 0.41`) than high-count hits like `CXCL9` (`baseMean = 12,919`).
- **Planned extensions:** Stratify `On vs Pre` by clinical response (`response × visit` interaction model), check tissue-site covariates, and test a baseline `scikit-learn` response classifier on pre-treatment signatures.

---

## Repository Structure

```text
├── data/
│   └── README.md             # GSE91061 download instructions (raw files gitignored)
├── src/
│   ├── preprocessing.py      # Count loading, GEO metadata parsing, filtering, log-CPM, PCA
│   └── plotting.py           # MyGene symbol mapping, volcano plot, clustered heatmap
├── notebooks/
│   └── 01_eda_and_dge.ipynb  # End-to-end QC, PyDESeq2 DGE, plots, and GSEA
├── results/                  # Exported DEG and GSEA tables (CSV)
├── figures/                  # Publication-resolution PNG outputs (300 DPI)
└── requirements.txt          # Pinned Python dependencies
```

## How to Reproduce

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

Download the two `GSE91061` files described in [`data/README.md`](data/README.md) into `data/raw/`, then run `notebooks/01_eda_and_dge.ipynb` top to bottom.

---

## Author

**Carel Tan Min Jie** — BComp (Hons) Computer Science (Minor in Bioinformatics), NUS | Co-author on *bioRxiv* PD-L1 nsSNV preprint ([DOI: 10.1101/2025.06.17.660108](https://doi.org/10.1101/2025.06.17.660108))  
[LinkedIn](https://www.linkedin.com/in/carel-tan-072852207) · careltmj@gmail.com