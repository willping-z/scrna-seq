#!/bin/bash
#SBATCH --job-name=scrna_dl
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/slurm/%x_%j.out
#SBATCH --error=logs/slurm/%x_%j.err

set -euo pipefail
ROOT=${SLURM_SUBMIT_DIR:-$(cd "$(dirname "$0")/../.." && pwd)}
cd "$ROOT"
mkdir -p logs/slurm data/raw

echo "start $(date) host=$(hostname) job=${SLURM_JOB_ID:-local}"
source "$ROOT/.venv/bin/activate"
export PYTHONUNBUFFERED=1

DATASET=${DATASET:-both}
python -u scripts/download_data.py --dataset "$DATASET"

echo "end $(date)"
