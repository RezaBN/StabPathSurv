#!/bin/bash
#SBATCH --job-name=rbn-transfer-ext
#SBATCH --time=02:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/pathway-transfer-ext-%j.out
#SBATCH --error=logs/pathway-transfer-ext-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONNOUSERSITE=1
: "${OS_ORIGIN_NOTE:?Set OS_ORIGIN_NOTE to documented time origin or explicit unverified sensitivity note}"
python scripts/run_pathway_transfer.py evaluate --model-dir results/pathway_transfer_v1/model \
  --out results/pathway_transfer_v1/external_ac_icam --os-origin-note "$OS_ORIGIN_NOTE" \
  --os-origin-status "${OS_ORIGIN_STATUS:-unverified}"
