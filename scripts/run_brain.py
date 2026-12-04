#!/usr/bin/env python3
"""Run advanced mouse brain (10x E18) pipeline."""

from __future__ import annotations

import sys
from pathlib import Path

import scanpy as sc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from download_data import download_brain  # noqa: E402
from pipeline_core import BRAIN_MARKERS, run_advanced_pipeline, setup_scanpy  # noqa: E402


def main() -> None:
    setup_scanpy()
    raw_path = ROOT / "data" / "raw" / "mouse_brain_10x" / "brain_raw.h5ad"
    if not raw_path.exists():
        download_brain()
    adata = sc.read_h5ad(raw_path)
    print(f"[brain] loaded {raw_path} shape={adata.shape}")
    run_advanced_pipeline(
        adata,
        name="brain",
        panels=BRAIN_MARKERS,
        min_genes=200,
        max_mito=10.0,  # brain often cleaner; still inspect figures
        max_counts=None,
        expected_doublet_rate=0.04,
        n_top_genes=2000,
        main_resolution=0.5,
    )
    print("[brain] pipeline finished")


if __name__ == "__main__":
    main()
