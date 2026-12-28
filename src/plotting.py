from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
import requests
import seaborn as sns


def map_entrez_to_symbols(
    entrez_ids: list[str] | pd.Index, chunk_size: int = 1000
) -> dict[str, str]:
    """Batch-query MyGene.info API to map human Entrez Gene IDs to HGNC symbols."""
    url = "https://mygene.info/v3/query"
    unique_ids = list(dict.fromkeys(str(g) for g in entrez_ids))
    id_to_symbol: dict[str, str] = {}

    for i in range(0, len(unique_ids), chunk_size):
        batch = unique_ids[i : i + chunk_size]
        resp = requests.post(
            url,
            data={
                "q": ",".join(batch),
                "scopes": "entrezgene",
                "fields": "symbol",
                "species": "human",
            },
            timeout=30,
        )
        resp.raise_for_status()
        for hit in resp.json():
            q = str(hit.get("query", ""))
            sym = hit.get("symbol")
            if sym and q not in id_to_symbol:
                id_to_symbol[q] = sym

    return id_to_symbol


def plot_volcano(
    res_df: pd.DataFrame,
    output_path: str | Path,
    padj_thresh: float = 0.05,
    lfc_thresh: float = 1.0,
    n_labels: int = 10,
    title: str = "Volcano Plot: Paired On vs Pre Nivolumab (GSE91061)",
) -> None:
    """Plot log2 fold change vs -log10(padj) and highlight significant DEGs."""
    df = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
    df["neg_log10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

    up_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] >= lfc_thresh)
    down_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] <= -lfc_thresh)
    sig_mask = up_mask | down_mask

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(
        df.loc[~sig_mask, "log2FoldChange"],
        df.loc[~sig_mask, "neg_log10_padj"],
        color="#b0b0b0",
        s=12,
        alpha=0.45,
        label=f"Not significant ({(~sig_mask).sum():,})",
        zorder=1,
    )
    ax.scatter(
        df.loc[down_mask, "log2FoldChange"],
        df.loc[down_mask, "neg_log10_padj"],
        color="#2b6cb0",
        s=28,
        alpha=0.9,
        label=f"Downregulated ({down_mask.sum()})",
        zorder=2,
    )
    ax.scatter(
        df.loc[up_mask, "log2FoldChange"],
        df.loc[up_mask, "neg_log10_padj"],
        color="#c53030",
        s=28,
        alpha=0.9,
        label=f"Upregulated ({up_mask.sum()})",
        zorder=2,
    )

    # Dashed cutoff lines
    ax.axhline(-np.log10(padj_thresh), color="0.35", linestyle="--", linewidth=0.9)
    ax.axvline(lfc_thresh, color="0.35", linestyle="--", linewidth=0.9)
    ax.axvline(-lfc_thresh, color="0.35", linestyle="--", linewidth=0.9)

    # Label significant DEGs with staggered offsets so tied points don't collide
    to_label = (
        df.loc[sig_mask]
        .assign(_sort_y=lambda d: -d["neg_log10_padj"])
        .sort_values(["_sort_y", "log2FoldChange"])
        .head(n_labels)
    )
    offsets = [(-48, 10), (14, 10), (14, -4), (-48, -4), (12, 8), (-48, 18)]
    for k, (gene_id, row) in enumerate(to_label.iterrows()):
        label = str(row["gene_symbol"]) if "gene_symbol" in row else str(gene_id)
        dx, dy = offsets[k % len(offsets)]
        ha = "right" if dx < 0 else "left"
        ax.annotate(
            label,
            xy=(row["log2FoldChange"], row["neg_log10_padj"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.5,
            fontweight="bold",
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", color="0.45", lw=0.7),
        )

    ax.set_xlabel("log2 Fold Change (On vs Pre)")
    ax.set_ylabel("-log10 (adjusted p-value)")
    ax.set_title(title)
    ax.set_ylim(bottom=0, top=max(df["neg_log10_padj"].max() * 1.18, 3.0))
    ax.legend(frameon=True, loc="upper left")
    fig.tight_layout()

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_top_deg_heatmap(
    log_norm: pd.DataFrame,
    res_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    output_path: str | Path,
    n_genes: int = 30,
) -> None:
    """Plot row z-scored expression heatmap of top N genes ordered by adjusted p-value."""
    log_norm_str = log_norm.copy()
    log_norm_str.columns = log_norm_str.columns.astype(str)

    ordered_res = res_df.dropna(subset=["padj"]).sort_values("padj")
    top_ids = [str(g) for g in ordered_res.index if str(g) in log_norm_str.columns][:n_genes]

    meta_ordered = (
        meta_df.assign(_v=meta_df["visit"].astype(str).map({"Pre": 0, "On": 1}).fillna(2))
        .sort_values(["_v", "patient"])
    )

    mat = log_norm_str.loc[meta_ordered.index, top_ids]
    z = (mat - mat.mean(axis=0)) / mat.std(axis=0).replace(0, np.nan)
    z = z.T.fillna(0)

    if "gene_symbol" in ordered_res.columns:
        sym_lookup = ordered_res["gene_symbol"].astype(str).to_dict()
        sym_str_lookup = {str(k): v for k, v in sym_lookup.items()}
        raw_labels = [sym_str_lookup.get(g, g) for g in top_ids]
        counts = pd.Series(raw_labels).value_counts()
        z.index = [
            f"{lbl} ({gid})" if counts[lbl] > 1 else lbl
            for gid, lbl in zip(top_ids, raw_labels)
        ]

    palette = {"Pre": "#4a5568", "On": "#dd6b20"}
    col_colors = meta_ordered["visit"].astype(str).map(palette).rename("Visit")

    g = sns.clustermap(
        z,
        cmap="vlag",
        center=0,
        vmin=-2.5,
        vmax=2.5,
        col_cluster=False,
        row_cluster=True,
        col_colors=col_colors,
        xticklabels=False,
        yticklabels=True,
        figsize=(11, 9),
        cbar_pos=(0.02, 0.80, 0.025, 0.14),
        cbar_kws={"label": "Row z-score\n(log2 CPM)"},
    )
    g.ax_heatmap.set_xlabel("Samples (43 Pre-treatment → 43 On-treatment, matched order)")
    g.ax_heatmap.set_ylabel("")
    g.fig.suptitle(
        f"Top {len(top_ids)} Genes by Adjusted p-value (Paired On vs Pre, GSE91061)",
        y=1.02,
        fontsize=12,
        fontweight="bold",
    )

    handles = [
        Patch(facecolor=palette["Pre"], label="Pre-treatment"),
        Patch(facecolor=palette["On"], label="On-treatment"),
    ]
    g.fig.legend(
        handles=handles,
        title="Visit",
        loc="upper right",
        bbox_to_anchor=(0.98, 0.99),
        frameon=True,
    )

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    g.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(g.fig)