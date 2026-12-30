#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --partition=g2
#SBATCH --job-name=PI_standard
#SBATCH -o prepare_%j.out
#SBATCH -e prepare_%j.err

set -e
cd "$SLURM_SUBMIT_DIR"
# 필요한 경우 이 위치에서 Python 환경과 xTB 모듈을 활성화
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS=1
command -v xtb
python -u "$HOME/python/PI-Polar/main.py" prepare \
  --input input.xlsx --mode standard --work work_standard
