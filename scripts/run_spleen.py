#!/usr/bin/env python3
"""Run advanced mouse spleen (Tabula Muris droplet) pipeline."""

from __future__ import annotations

import sys
from pathlib import Path

import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from download_data import download_spleen_from_cellxgene_census_or_tm  # noqa: E402
from pipeline_core import SPLEEN_MARKERS, run_advanced_pipeline, setup_scanpy  # noqa: E402


def main() -> None:
    setup_scanpy()
    raw_path = ROOT / "data" / "raw" / "mouse_spleen_tm" / "spleen_raw.h5ad"
    if not raw_path.exists():
        download_spleen_from_cellxgene_census_or_tm()
    adata = sc.read_h5ad(raw_path)
    # Cap size for teaching runtime if extremely large
    if adata.n_obs > 15000:
        print(f"[spleen] subsample {adata.n_obs} -> 12000 for teaching runtime")
        sc.pp.subsample(adata, n_obs=12000, random_state=0)
    print(f"[spleen] loaded shape={adata.shape}")
    run_advanced_pipeline(
        adata,
        name="spleen",
        panels=SPLEEN_MARKERS,
        min_genes=200,
        max_mito=15.0,
        max_counts=None,
        expected_doublet_rate=0.06,
        n_top_genes=2000,
        main_resolution=0.4,
    )
    print("[spleen] pipeline finished")


if __name__ == "__main__":
    main()
