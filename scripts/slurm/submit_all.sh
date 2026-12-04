#!/bin/bash
# Submit full mouse scRNA learning pipeline on SLURM.
# Usage (from project root):
#   bash scripts/slurm/submit_all.sh
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
mkdir -p logs/slurm
chmod +x scripts/slurm/job_*.sh scripts/slurm/submit_all.sh

if [[ ! -x "$ROOT/.venv/bin/python" ]]; then
  echo "ERROR: missing $ROOT/.venv — create venv and pip install -r requirements.txt first"
  exit 1
fi

LOG="logs/slurm/submitted_$(date +%Y%m%d_%H%M%S).txt"
: > "$LOG"
ln -sfn "$(basename "$LOG")" logs/slurm/submitted_latest.txt

echo "=== submit scRNA-mouse-learn ===" | tee -a "$LOG"

J_DL=$(sbatch --parsable --export=ALL,DATASET=both scripts/slurm/job_download.sh)
echo "download job=$J_DL" | tee -a "$LOG"

J_BRAIN=$(sbatch --parsable --dependency=afterok:"$J_DL" scripts/slurm/job_brain.sh)
echo "brain    job=$J_BRAIN  (afterok:$J_DL)" | tee -a "$LOG"

J_SPLEEN=$(sbatch --parsable --dependency=afterok:"$J_DL" scripts/slurm/job_spleen.sh)
echo "spleen   job=$J_SPLEEN (afterok:$J_DL)" | tee -a "$LOG"

J_CMP=$(sbatch --parsable --dependency=afterok:"$J_BRAIN":"$J_SPLEEN" scripts/slurm/job_compare.sh)
echo "compare  job=$J_CMP    (afterok:$J_BRAIN:$J_SPLEEN)" | tee -a "$LOG"

echo "=== queue ===" | tee -a "$LOG"
squeue -u "$USER" | tee -a "$LOG"
echo "submitted list: $LOG"
