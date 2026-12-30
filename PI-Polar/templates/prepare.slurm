#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --partition=g2
#SBATCH --job-name=PI_prepare
#SBATCH -o prepare_%j.out
#SBATCH -e prepare_%j.err

# Submit from the PI-Polar root with the Python environment activated.
# For xTB/CREST, load the corresponding module(s) at your site if needed.
cd "$SLURM_SUBMIT_DIR" || exit 2
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=1
python -u main.py prepare "$@"
