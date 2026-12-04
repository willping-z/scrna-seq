"""Shared advanced Scanpy pipeline for mouse brain / spleen tutorials."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_RAW = PROJECT_ROOT / "data" / "raw"
DATA_PROCESSED = PROJECT_ROOT / "data" / "processed"
FIGURES = PROJECT_ROOT / "figures"
RESULTS = PROJECT_ROOT / "results"

# Teaching marker panels (mouse symbols)
BRAIN_MARKERS = {
    "progenitor": ["Sox2", "Pax6", "Hes5", "Vim", "Eomes"],
    "excitatory": ["Neurod2", "Neurod6", "Slc17a7", "Tbr1"],
    "inhibitory": ["Gad1", "Gad2", "Dlx1", "Dlx2"],
    "glia_opc": ["Aqp4", "Gfap", "Olig1", "Olig2", "Pdgfra"],
    "microglia": ["Cx3cr1", "P2ry12", "C1qa"],
    "endo": ["Cldn5", "Pecam1"],
    "cycling": ["Mki67", "Top2a", "Pcna"],
}

SPLEEN_MARKERS = {
    "B": ["Cd79a", "Cd79b", "Ms4a1", "Cd19", "Ighm"],
    "plasma": ["Jchain", "Xbp1", "Sdc1"],
    "T": ["Cd3d", "Cd3e", "Cd3g", "Cd4", "Cd8a"],
    "NK": ["Ncr1", "Klrb1c", "Gzma"],
    "myeloid": ["Cd14", "Csf1r", "Adgre1", "Lyz2", "Itgax"],
    "neutrophil": ["S100a8", "S100a9"],
    "erythroid": ["Hba-a1", "Hba-a2", "Hbb-bs", "Gypa"],
    "endo": ["Pecam1", "Cdh5"],
}


def setup_scanpy(figdir: Path | None = None) -> None:
    import os

    os.environ.setdefault("MPLBACKEND", "Agg")
    sc.settings.verbosity = 2
    sc.settings.set_figure_params(dpi=120, facecolor="white", figsize=(5, 4))
    sc.settings.figdir = str(figdir or FIGURES)
    FIGURES.mkdir(parents=True, exist_ok=True)
    DATA_PROCESSED.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)


def ensure_unique_names(adata: sc.AnnData) -> sc.AnnData:
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return adata


def store_counts(adata: sc.AnnData) -> sc.AnnData:
    """Keep a raw-count copy in layers['counts']."""
    if "counts" not in adata.layers:
        if sparse.issparse(adata.X):
            adata.layers["counts"] = adata.X.copy()
        else:
            adata.layers["counts"] = np.array(adata.X, copy=True)
    return adata


def mito_gene_mask(adata: sc.AnnData) -> np.ndarray:
    names = adata.var_names.astype(str)
    return names.str.upper().str.startswith("MT-") | names.str.startswith("mt-")


def run_qc(
    adata: sc.AnnData,
    *,
    min_genes: int = 200,
    min_cells: int = 3,
    max_mito: float = 20.0,
    max_counts: float | None = None,
    min_counts: float | None = None,
    prefix: str = "qc",
) -> sc.AnnData:
    adata = adata.copy()
    adata.var["mt"] = mito_gene_mask(adata)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    fig, axs = plt.subplots(1, 3, figsize=(12, 3.5))
    sc.pl.violin(adata, ["n_genes_by_counts"], jitter=0.3, ax=axs[0], show=False)
    sc.pl.violin(adata, ["total_counts"], jitter=0.3, ax=axs[1], show=False)
    sc.pl.violin(adata, ["pct_counts_mt"], jitter=0.3, ax=axs[2], show=False)
    fig.suptitle(f"{prefix}: QC before filter")
    fig.tight_layout()
    fig.savefig(FIGURES / f"{prefix}_qc_violin_before.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    sc.pl.scatter(
        adata,
        x="total_counts",
        y="pct_counts_mt",
        show=False,
        save=False,
    )
    plt.title(f"{prefix}: counts vs mito%")
    plt.savefig(FIGURES / f"{prefix}_qc_scatter_mito.png", dpi=150, bbox_inches="tight")
    plt.close()

    n0 = adata.n_obs
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=min_cells)
    adata = adata[adata.obs["pct_counts_mt"] < max_mito].copy()
    if min_counts is not None:
        adata = adata[adata.obs["total_counts"] >= min_counts].copy()
    if max_counts is not None:
        adata = adata[adata.obs["total_counts"] <= max_counts].copy()
    print(f"[QC] {prefix}: {n0} -> {adata.n_obs} cells, {adata.n_vars} genes")
    return adata


def run_scrublet(adata: sc.AnnData, *, expected_doublet_rate: float = 0.06, prefix: str = "scrub") -> sc.AnnData:
    adata = adata.copy()
    # Prefer counts layer
    X = adata.layers["counts"] if "counts" in adata.layers else adata.X
    try:
        import scrublet as scr

        if sparse.issparse(X):
            counts = X.tocsc()
        else:
            counts = np.asarray(X)
        scrub = scr.Scrublet(counts, expected_doublet_rate=expected_doublet_rate)
        scores, preds = scrub.scrub_doublets(verbose=False)
        adata.obs["doublet_score"] = scores
        adata.obs["predicted_doublet"] = preds
    except Exception as exc:  # noqa: BLE001
        print(f"[Scrublet] fallback via scanpy pp.scrublet because: {exc}")
        sc.pp.scrublet(adata, expected_doublet_rate=expected_doublet_rate)
        if "predicted_doublet" not in adata.obs:
            # older API variants
            adata.obs["predicted_doublet"] = adata.obs.get("doublet_class", "singlet") == "doublet"

    n_dbl = int(np.sum(adata.obs["predicted_doublet"]))
    print(f"[Scrublet] {prefix}: predicted doublets = {n_dbl} / {adata.n_obs}")
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.hist(adata.obs["doublet_score"], bins=50, color="#4C78A8", edgecolor="white")
    ax.set_xlabel("doublet score")
    ax.set_ylabel("cells")
    ax.set_title(f"{prefix}: Scrublet scores")
    fig.tight_layout()
    fig.savefig(FIGURES / f"{prefix}_doublet_scores.png", dpi=150, bbox_inches="tight")
    plt.close(fig)

    adata = adata[~adata.obs["predicted_doublet"].astype(bool)].copy()
    return adata


def preprocess(
    adata: sc.AnnData,
    *,
    n_top_genes: int = 2000,
    n_pcs: int = 40,
    n_neighbors: int = 15,
    prefix: str = "pp",
) -> sc.AnnData:
    adata = adata.copy()
    store_counts(adata)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata

    try:
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat_v3", layer="counts")
    except Exception as exc:  # noqa: BLE001
        print(f"[HVG] seurat_v3 unavailable ({exc}); fallback to seurat flavor")
        sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor="seurat")

    sc.pl.highly_variable_genes(adata, show=False)
    plt.savefig(FIGURES / f"{prefix}_hvg.png", dpi=150, bbox_inches="tight")
    plt.close()

    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack", n_comps=min(n_pcs, adata.n_obs - 1, adata.n_vars - 1))
    sc.pl.pca_variance_ratio(adata, n_pcs=min(30, adata.obsm["X_pca"].shape[1]), show=False)
    plt.savefig(FIGURES / f"{prefix}_pca_variance.png", dpi=150, bbox_inches="tight")
    plt.close()

    sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=min(n_pcs, adata.obsm["X_pca"].shape[1]))
    sc.tl.umap(adata)
    return adata


def cluster_and_markers(
    adata: sc.AnnData,
    *,
    resolutions: Iterable[float] = (0.2, 0.4, 0.6, 0.8),
    key_added_prefix: str = "leiden",
    main_resolution: float = 0.4,
    prefix: str = "cluster",
) -> tuple[sc.AnnData, str]:
    adata = adata.copy()
    main_key = f"{key_added_prefix}_{main_resolution}"
    for res in resolutions:
        key = f"{key_added_prefix}_{res}"
        sc.tl.leiden(adata, resolution=res, key_added=key, flavor="igraph", n_iterations=2)
    if main_key not in adata.obs:
        main_key = f"{key_added_prefix}_{list(resolutions)[0]}"
    adata.obs["leiden"] = adata.obs[main_key].astype(str)

    sc.pl.umap(adata, color=["leiden", "pct_counts_mt", "total_counts"], wspace=0.35, show=False)
    plt.savefig(FIGURES / f"{prefix}_umap_leiden.png", dpi=150, bbox_inches="tight")
    plt.close()

    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=True)
    sc.pl.rank_genes_groups(adata, n_genes=10, sharey=False, show=False)
    plt.savefig(FIGURES / f"{prefix}_rank_genes.png", dpi=150, bbox_inches="tight")
    plt.close()

    # export marker table
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    out_csv = RESULTS / f"{prefix}_markers.csv"
    markers.to_csv(out_csv, index=False)
    print(f"[markers] wrote {out_csv}")
    return adata, main_key


def present_genes(adata: sc.AnnData, genes: Iterable[str]) -> list[str]:
    var_set = set(adata.raw.var_names if adata.raw is not None else adata.var_names)
    return [g for g in genes if g in var_set]


def plot_marker_panels(adata: sc.AnnData, panels: dict[str, list[str]], *, prefix: str) -> None:
    flat = []
    for genes in panels.values():
        flat.extend(genes)
    genes = present_genes(adata, flat)
    if not genes:
        print(f"[markers] no panel genes found for {prefix}")
        return
    sc.pl.dotplot(adata, var_names=genes, groupby="leiden", standard_scale="var", show=False)
    plt.savefig(FIGURES / f"{prefix}_marker_dotplot.png", dpi=150, bbox_inches="tight")
    plt.close()
    sc.pl.umap(adata, color=genes[: min(6, len(genes))], frameon=False, show=False)
    plt.savefig(FIGURES / f"{prefix}_marker_umap.png", dpi=150, bbox_inches="tight")
    plt.close()


def annotate_from_markers(
    adata: sc.AnnData,
    mapping: dict[str, str],
    *,
    cluster_key: str = "leiden",
    label_key: str = "cell_type",
) -> sc.AnnData:
    adata = adata.copy()
    adata.obs[label_key] = adata.obs[cluster_key].astype(str).map(mapping).fillna("Unknown")
    sc.pl.umap(adata, color=[cluster_key, label_key], legend_loc="on data", show=False)
    plt.savefig(FIGURES / f"annotate_{label_key}_umap.png", dpi=150, bbox_inches="tight")
    plt.close()
    return adata


def auto_annotate_by_score(
    adata: sc.AnnData,
    panels: dict[str, list[str]],
    *,
    label_key: str = "cell_type",
    prefix: str = "annotate",
) -> sc.AnnData:
    """Score each marker panel and assign majority label per Leiden cluster."""
    adata = adata.copy()
    score_names = []
    for name, genes in panels.items():
        use = present_genes(adata, genes)
        if len(use) < 2:
            continue
        key = f"score_{name}"
        sc.tl.score_genes(adata, gene_list=use, score_name=key, use_raw=True)
        score_names.append((name, key))
    if not score_names:
        adata.obs[label_key] = "Unknown"
        return adata

    cluster_labels = {}
    for cl in adata.obs["leiden"].unique():
        sub = adata.obs.loc[adata.obs["leiden"] == cl]
        means = {name: float(sub[key].mean()) for name, key in score_names}
        cluster_labels[str(cl)] = max(means, key=means.get)
    adata.obs[label_key] = adata.obs["leiden"].astype(str).map(cluster_labels)
    sc.pl.umap(adata, color=["leiden", label_key], legend_loc="on data", wspace=0.4, show=False)
    plt.savefig(FIGURES / f"{prefix}_{label_key}_auto_umap.png", dpi=150, bbox_inches="tight")
    plt.close()
    return adata


def cluster_de(
    adata: sc.AnnData,
    *,
    groupby: str = "leiden",
    prefix: str = "de",
    n_genes: int = 50,
) -> pd.DataFrame:
    sc.tl.rank_genes_groups(adata, groupby=groupby, method="wilcoxon", use_raw=True, key_added="de_clusters")
    df = sc.get.rank_genes_groups_df(adata, group=None, key="de_clusters")
    df = df.groupby("group", group_keys=False).head(n_genes)
    out = RESULTS / f"{prefix}_cluster_de_top{n_genes}.csv"
    df.to_csv(out, index=False)
    print(f"[DE] wrote {out}")
    sc.pl.rank_genes_groups(adata, n_genes=5, key="de_clusters", sharey=False, show=False)
    plt.savefig(FIGURES / f"{prefix}_cluster_de.png", dpi=150, bbox_inches="tight")
    plt.close()
    return df


def run_paga(adata: sc.AnnData, *, groupby: str = "leiden", prefix: str = "paga") -> sc.AnnData:
    adata = adata.copy()
    sc.tl.paga(adata, groups=groupby)
    sc.pl.paga(adata, color=groupby, show=False)
    plt.savefig(FIGURES / f"{prefix}_paga.png", dpi=150, bbox_inches="tight")
    plt.close()
    sc.tl.umap(adata, init_pos="paga")
    sc.pl.umap(adata, color=groupby, legend_loc="on data", show=False)
    plt.savefig(FIGURES / f"{prefix}_umap_paga_init.png", dpi=150, bbox_inches="tight")
    plt.close()
    return adata


def save_adata(adata: sc.AnnData, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(path)
    print(f"[save] {path}  shape={adata.shape}")


def write_summary(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"[summary] {path}")


def run_advanced_pipeline(
    adata: sc.AnnData,
    *,
    name: str,
    panels: dict[str, list[str]],
    min_genes: int = 200,
    max_mito: float = 20.0,
    max_counts: float | None = None,
    expected_doublet_rate: float = 0.06,
    n_top_genes: int = 2000,
    main_resolution: float = 0.4,
) -> sc.AnnData:
    setup_scanpy()
    adata = ensure_unique_names(adata)
    store_counts(adata)

    adata = run_qc(
        adata,
        min_genes=min_genes,
        max_mito=max_mito,
        max_counts=max_counts,
        prefix=f"{name}_qc",
    )
    store_counts(adata)
    adata = run_scrublet(adata, expected_doublet_rate=expected_doublet_rate, prefix=f"{name}_scrub")
    store_counts(adata)

    adata = preprocess(adata, n_top_genes=n_top_genes, prefix=f"{name}_pp")
    adata, _ = cluster_and_markers(
        adata,
        resolutions=(0.2, 0.4, 0.6, 0.8),
        main_resolution=main_resolution,
        prefix=f"{name}_cluster",
    )
    plot_marker_panels(adata, panels, prefix=f"{name}")
    adata = auto_annotate_by_score(adata, panels, label_key="cell_type", prefix=name)
    cluster_de(adata, groupby="leiden", prefix=f"{name}_de")
    # also DE by provisional cell type if enough groups
    if adata.obs["cell_type"].nunique() > 1:
        cluster_de(adata, groupby="cell_type", prefix=f"{name}_de_celltype")
    adata = run_paga(adata, groupby="leiden", prefix=f"{name}_paga")

    out_h5ad = RESULTS / f"{name}_annotated.h5ad"
    save_adata(adata, out_h5ad)
    save_adata(adata, DATA_PROCESSED / f"{name}_annotated.h5ad")
    write_summary(
        RESULTS / f"{name}_summary.json",
        {
            "name": name,
            "n_obs": int(adata.n_obs),
            "n_vars": int(adata.n_vars),
            "n_clusters": int(adata.obs["leiden"].nunique()),
            "cell_types": adata.obs["cell_type"].value_counts().to_dict(),
        },
    )
    return adata
