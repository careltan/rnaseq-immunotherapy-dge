# Dataset: GSE91061

Raw bulk RNA-seq counts and sample metadata from **Riaz et al. (Cell, 2017)** profiling melanoma tumor biopsies collected before and during anti-PD-1 (nivolumab) immunotherapy.

- **GEO Accession:** [GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061)
- **Cohort:** 109 human melanoma RNA-seq samples (51 pre-treatment, 58 on-treatment across 65 patients)
- **Raw Data Policy:** Files in `data/raw/` are excluded from Git via `.gitignore`.

## How to Download
Place both files from the GEO page above into `data/raw/`:
1. `GSE91061_BMS038109Sample.hg19KnownGene.raw.csv.gz` *(Supplementary file — raw integer counts)*
2. `GSE91061_series_matrix.txt.gz` *(Download family → Series Matrix File(s) — clinical/sample metadata)*
