#!/usr/bin/env python3
"""Download mouse brain (10x neuron_1k_v3) and Tabula Muris droplet spleen."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import tarfile
import urllib.request
from pathlib import Path

import scanpy as sc

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW = PROJECT_ROOT / "data" / "raw"

UA = {
    "User-Agent": (
        "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 "
        "(KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36"
    )
}

BRAIN_H5_URL = (
    "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_1k_v3/"
    "neuron_1k_v3_filtered_feature_bc_matrix.h5"
)
BRAIN_TAR_URL = (
    "https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_1k_v3/"
    "neuron_1k_v3_filtered_feature_bc_matrix.tar.gz"
)
BRAIN_DIR = RAW / "mouse_brain_10x"

# GEO sample FTP (series/suppl paths 404; use /geo/samples/...)
SPLEEN_GEO_URLS = [
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3040nnn/GSM3040897/suppl/GSM3040897_Spleen-10X_P4_7.tar.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3040nnn/GSM3040904/suppl/GSM3040904_Spleen-10X_P7_6.tar.gz",
]
SPLEEN_SENIS_H5_URL = (
    "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/"
    "TabulaMurisSenisData/tabula-muris-senis-droplet/Spleen_counts.h5"
)
SPLEEN_DIR = RAW / "mouse_spleen_tm"


def _download(url: str, dest: Path, force: bool = False) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        print(f"[skip] exists: {dest}")
        return dest
    print(f"[download] {url}\n  -> {dest}")
    # Prefer wget (resume + retries); fall back to urllib
    if shutil.which("wget"):
        cmd = [
            "wget",
            "-c",
            "--tries=30",
            "--timeout=60",
            "--waitretry=5",
            "-O",
            str(dest),
            url,
        ]
        subprocess.check_call(cmd)
    else:
        tmp = dest.with_suffix(dest.suffix + ".part")
        req = urllib.request.Request(url, headers=UA)
        with urllib.request.urlopen(req, timeout=1800) as resp, open(tmp, "wb") as fh:
            shutil.copyfileobj(resp, fh)
        tmp.replace(dest)
    print(f"[ok] {dest} ({dest.stat().st_size / 1e6:.1f} MB)")
    return dest


def download_brain(force: bool = False) -> Path:
    BRAIN_DIR.mkdir(parents=True, exist_ok=True)
    out = BRAIN_DIR / "brain_raw.h5ad"
    if out.exists() and out.stat().st_size > 0 and not force:
        print(f"[skip] exists: {out}")
        return out

    h5_path = BRAIN_DIR / "neuron_1k_v3_filtered_feature_bc_matrix.h5"
    try:
        _download(BRAIN_H5_URL, h5_path, force=force)
        adata = sc.read_10x_h5(h5_path)
    except Exception as exc:  # noqa: BLE001
        print(f"[brain] h5 failed ({exc}); trying tar.gz mtx")
        tar_path = BRAIN_DIR / "neuron_1k_v3_filtered_feature_bc_matrix.tar.gz"
        _download(BRAIN_TAR_URL, tar_path, force=force)
        with tarfile.open(tar_path, "r:gz") as tf:
            tf.extractall(BRAIN_DIR, filter=tarfile.TAR_FILTER_DATA if hasattr(tarfile, "TAR_FILTER_DATA") else None)
        mtx_dirs = [p.parent for p in BRAIN_DIR.rglob("matrix.mtx*")]
        if not mtx_dirs:
            raise FileNotFoundError("No matrix.mtx after brain extract")
        adata = sc.read_10x_mtx(mtx_dirs[0])

    adata.var_names_make_unique()
    adata.obs["dataset"] = "mouse_brain_10x_neuron_1k_v3"
    adata.obs["tissue"] = "brain"
    adata.obs["source_url"] = BRAIN_H5_URL
    adata.write_h5ad(out)
    print(f"[brain] wrote {out} shape={adata.shape}")
    return out


def _read_10x_from_tar(tar_path: Path, extract_root: Path) -> sc.AnnData:
    if extract_root.exists():
        shutil.rmtree(extract_root)
    extract_root.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tar_path, "r:gz") as tf:
        tf.extractall(extract_root)
    mtx_dirs = [p.parent for p in extract_root.rglob("matrix.mtx*")]
    if not mtx_dirs:
        raise FileNotFoundError(f"No matrix.mtx under {extract_root}")
    return sc.read_10x_mtx(mtx_dirs[0])


def download_spleen(force: bool = False) -> Path:
    SPLEEN_DIR.mkdir(parents=True, exist_ok=True)
    out = SPLEEN_DIR / "spleen_raw.h5ad"
    if out.exists() and out.stat().st_size > 0 and not force:
        print(f"[skip] exists: {out}")
        return out

    adatas = []
    last_err: Exception | None = None
    for url in SPLEEN_GEO_URLS:
        try:
            name = Path(url).name
            tar_path = SPLEEN_DIR / name
            _download(url, tar_path, force=force)
            extract_root = SPLEEN_DIR / name.replace(".tar.gz", "")
            ad = _read_10x_from_tar(tar_path, extract_root)
            channel = name.split("_Spleen-")[-1].replace(".tar.gz", "")
            ad.obs["channel"] = channel
            ad.obs_names = [f"{channel}_{b}" for b in ad.obs_names.astype(str)]
            adatas.append(ad)
            print(f"[spleen] channel {channel} shape={ad.shape}")
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            print(f"[spleen] GEO channel failed: {exc}")

    if not adatas:
        raise RuntimeError(f"Failed to download spleen data from GEO. Last error: {last_err}")

    if len(adatas) == 1:
        adata = adatas[0]
    else:
        adata = sc.concat(adatas, join="outer")
    adata.var_names_make_unique()
    adata.obs["dataset"] = "tabula_muris_droplet_spleen"
    adata.obs["tissue"] = "spleen"
    adata.write_h5ad(out)
    print(f"[spleen] wrote {out} shape={adata.shape}")
    return out


def download_spleen_from_cellxgene_census_or_tm(force: bool = False) -> Path:
    return download_spleen(force=force)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", choices=["brain", "spleen", "both"], default="both")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    if args.dataset in {"brain", "both"}:
        download_brain(force=args.force)
    if args.dataset in {"spleen", "both"}:
        download_spleen(force=args.force)
    print("[done] download complete")


if __name__ == "__main__":
    main()
