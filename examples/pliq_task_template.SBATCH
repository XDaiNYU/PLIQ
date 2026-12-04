#!/bin/bash
#SBATCH --job-name=pliq
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --output=slurm-%j.out
#SBATCH --error=slurm-%j.err
##SBATCH --account=YOUR_ACCOUNT    # remove one '#' if your cluster requires an account

# PLIQ stepwise run for one slice of cases. generate_sbatch.sh fills in the job name, PLIQ_RUN_ROOT,
# the input paths, the slice, and the output files. To use this file by hand, replace every /path/to/...
# Default settings are used (BINANA hydrogens stripped on both sides, TM-score on).

set -euo pipefail

OUT_DIR="${SLURM_SUBMIT_DIR:-$(pwd)}"

# The cloned PLIQ repository (after `pip install .`): `import pliq` works and it contains
# examples/run_pliq_stepwise_hpc.py.
PLIQ_RUN_ROOT=/path/to/PLIQ
cd "${PLIQ_RUN_ROOT}"

# Activate the Python environment in which PLIQ is installed, for example:
#   module load anaconda3 && source activate pliq
# or run the python command below inside your container (singularity exec ... bash -lc "...").

python examples/run_pliq_stepwise_hpc.py \
  --csv-file /path/to/cases.csv \
  --slice-start 0 --slice-stop 5 \
  --path-ref-lig /path/to/references \
  --path-ref-pro /path/to/references \
  --path-docked /path/to/predictions \
  --saved-csv "${OUT_DIR}/pliq_stepwise_01.csv" \
  --per-model-dir "${OUT_DIR}/per_model" \
  --n-models 20
