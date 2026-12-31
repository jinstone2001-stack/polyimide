#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --partition=g2
#SBATCH --job-name=PI_stream
#SBATCH -o stream_%j.out
#SBATCH -e stream_%j.err

set -e
cd "$SLURM_SUBMIT_DIR"
# 필요한 경우 이 위치에서 Python 환경과 xTB 모듈을 활성화
export OMP_NUM_THREADS="$SLURM_CPUS_PER_TASK"
export OPENBLAS_NUM_THREADS=1
command -v xtb
python -u "$HOME/python/PI-Polar/main.py" run --execute --stream \
  --mode standard --work work_standard "$@"
