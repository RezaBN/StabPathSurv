#!/bin/bash
#SBATCH --job-name=rbn-transfer-dev
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=logs/pathway-transfer-dev-%j.out
#SBATCH --error=logs/pathway-transfer-dev-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONNOUSERSITE=1
ROOT=results/pathway_transfer_v1
mkdir -p "$ROOT"
python scripts/run_pathway_transfer.py universe --out "$ROOT/universe"
python scripts/run_pathway_transfer.py cv --universe "$ROOT/universe" --out "$ROOT/cv"
python scripts/run_pathway_transfer.py fit --universe "$ROOT/universe" --cv-dir "$ROOT/cv" --out "$ROOT/model"
