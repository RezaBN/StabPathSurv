#!/bin/bash
#SBATCH --job-name=rbn-transfer-v2-dev
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=logs/pathway-transfer-v2-dev-%j.out
#SBATCH --error=logs/pathway-transfer-v2-dev-%j.err
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source .venv/bin/activate
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONUNBUFFERED=1 PYTHONNOUSERSITE=1
ROOT=results/pathway_transfer_v2
UNIVERSE=results/pathway_transfer_v1/universe
mkdir -p "$ROOT"
python scripts/run_pathway_transfer_v2.py cv --universe "$UNIVERSE" --out "$ROOT/cv"
python scripts/run_pathway_transfer_v2.py lock --universe "$UNIVERSE" --cv-dir "$ROOT/cv" --out "$ROOT/model"
