#!/usr/bin/env python3
"""Compare brain vs spleen pipeline outputs (method contrast, not forced integration)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from pipeline_core import FIGURES, RESULTS, setup_scanpy  # noqa: E402


def main() -> None:
    setup_scanpy()
    brain_path = RESULTS / "brain_annotated.h5ad"
    spleen_path = RESULTS / "spleen_annotated.h5ad"
    if not brain_path.exists() or not spleen_path.exists():
        raise SystemExit("Missing annotated h5ad. Run run_brain.py and run_spleen.py first.")

    brain = sc.read_h5ad(brain_path)
    spleen = sc.read_h5ad(spleen_path)

    # Side-by-side UMAPs
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    sc.pl.umap(brain, color="cell_type", ax=axs[0], show=False, title="Brain (E18) cell_type")
    sc.pl.umap(spleen, color="cell_type", ax=axs[1], show=False, title="Spleen cell_type")
    fig.tight_layout()
    fig.savefig(FIGURES / "compare_umap_celltype.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # QC distribution contrast
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
    axs[0].hist(brain.obs["n_genes_by_counts"], bins=40, alpha=0.6, label="brain")
    axs[0].hist(spleen.obs["n_genes_by_counts"], bins=40, alpha=0.6, label="spleen")
    axs[0].set_title("n_genes")
    axs[0].legend()
    axs[1].hist(brain.obs["total_counts"], bins=40, alpha=0.6, label="brain")
    axs[1].hist(spleen.obs["total_counts"], bins=40, alpha=0.6, label="spleen")
    axs[1].set_title("total_counts")
    axs[2].hist(brain.obs["pct_counts_mt"], bins=40, alpha=0.6, label="brain")
    axs[2].hist(spleen.obs["pct_counts_mt"], bins=40, alpha=0.6, label="spleen")
    axs[2].set_title("pct_counts_mt")
    fig.suptitle("QC distributions: same metrics, different tissues")
    fig.tight_layout()
    fig.savefig(FIGURES / "compare_qc_hist.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    # Resolution sensitivity: number of clusters
    rows = []
    for name, adata in [("brain", brain), ("spleen", spleen)]:
        for col in adata.obs.columns:
            if col.startswith("leiden_"):
                rows.append(
                    {
                        "dataset": name,
                        "key": col,
                        "n_clusters": int(adata.obs[col].nunique()),
                    }
                )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "compare_resolution_clusters.csv", index=False)

    if not df.empty:
        fig, ax = plt.subplots(figsize=(6, 4))
        for name, sub in df.groupby("dataset"):
            # extract resolution float from key leiden_0.4
            x = sub["key"].str.replace("leiden_", "", regex=False).astype(float)
            ax.plot(x, sub["n_clusters"], marker="o", label=name)
        ax.set_xlabel("Leiden resolution")
        ax.set_ylabel("# clusters")
        ax.set_title("Resolution sensitivity")
        ax.legend()
        fig.tight_layout()
        fig.savefig(FIGURES / "compare_resolution.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    summary = {
        "brain_cells": int(brain.n_obs),
        "spleen_cells": int(spleen.n_obs),
        "brain_types": brain.obs["cell_type"].value_counts().to_dict(),
        "spleen_types": spleen.obs["cell_type"].value_counts().to_dict(),
        "note": "Method comparison only; no cross-tissue batch integration.",
    }
    (RESULTS / "compare_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print("[compare] wrote figures and results/compare_summary.json")


if __name__ == "__main__":
    main()
