from __future__ import annotations

import gzip
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA


def load_counts(counts_path: str | Path) -> pd.DataFrame:
    """Load raw count CSV (genes x samples) and return samples x genes integers."""
    df = pd.read_csv(counts_path, index_col=0)
    df = df.fillna(0)
    if df.index.duplicated().any():
        df = df.groupby(df.index).sum()
    return df.T.round().astype(int)


def parse_geo_series_matrix(matrix_path: str | Path) -> pd.DataFrame:
    """Parse sample metadata from a gzipped NCBI GEO series matrix file."""
    titles: list[str] = []
    accessions: list[str] = []
    char_rows: list[list[str]] = []

    with gzip.open(matrix_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            parts = [col.strip().strip('"') for col in line.rstrip("\n").split("\t")]
            key, vals = parts[0], parts[1:]
            if key == "!Sample_title":
                titles = vals
            elif key == "!Sample_geo_accession":
                accessions = vals
            elif key == "!Sample_characteristics_ch1":
                char_rows.append(vals)

    meta = pd.DataFrame({"geo_accession": accessions, "sample_title": titles})
    for i, row in enumerate(char_rows):
        parsed_keys: list[str] = []
        parsed_vals: list[str] = []
        for entry in row:
            if ":" in entry:
                k, v = entry.split(":", 1)
                parsed_keys.append(k.strip().lower().replace(" ", "_"))
                parsed_vals.append(v.strip())
            else:
                parsed_keys.append(f"char_{i}")
                parsed_vals.append(entry.strip())
        col_name = pd.Series(parsed_keys).mode().iloc[0]
        if col_name in meta.columns:
            col_name = f"{col_name}_{i}"
        meta[col_name] = parsed_vals

    return meta


def filter_low_counts(
    counts: pd.DataFrame, min_count: int = 10, min_samples: int = 5
) -> pd.DataFrame:
    """Keep genes with >= min_count reads in at least min_samples samples."""
    keep_mask = (counts >= min_count).sum(axis=0) >= min_samples
    return counts.loc[:, keep_mask].copy()


def normalize_log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    """Compute log2(CPM + 1) for exploratory QC/PCA (not for DESeq2 input)."""
    lib_sizes = counts.sum(axis=1).replace(0, np.nan)
    cpm = counts.div(lib_sizes, axis=0) * 1e6
    return np.log2(cpm + 1)


def run_pca_and_plot(
    log_norm: pd.DataFrame,
    color_by: pd.Series,
    output_path: str | Path,
    n_top_genes: int = 500,
    title: str = "PCA of Top 500 Variable Genes (GSE91061)",
) -> pd.DataFrame:
    """Run 2D PCA on mean-centered top variable genes and save a PNG plot."""
    k = min(n_top_genes, log_norm.shape[1])
    top_genes = log_norm.var(axis=0).nlargest(k).index
    x = log_norm[top_genes]
    x_centered = x - x.mean(axis=0)

    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(x_centered)
    var_exp = pca.explained_variance_ratio_ * 100

    pc_df = pd.DataFrame(
        {
            "PC1": coords[:, 0],
            "PC2": coords[:, 1],
            "group": color_by.reindex(log_norm.index).fillna("Unknown"),
        },
        index=log_norm.index,
    )

    fig, ax = plt.subplots(figsize=(7, 5))
    sns.scatterplot(data=pc_df, x="PC1", y="PC2", hue="group", s=60, alpha=0.85, ax=ax)
    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}% variance)")
    ax.set_title(title)
    ax.legend(title=color_by.name or "Group", bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout()

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return pc_df