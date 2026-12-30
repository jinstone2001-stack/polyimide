#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=@NPROC@
#SBATCH --partition=@PARTITION@
#SBATCH --job-name=polar
#SBATCH -o g16_%j.out
#SBATCH -e g16%j.err

# Run one independent calculation inside this attempt directory.
cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 2
module purge || exit 3
export OMP_NUM_THREADS=@NPROC@
source @SETUP@ || exit 4
export JOB=opt_g16
command -v g16 >/dev/null || { echo "g16 not found" >&2; exit 5; }
[[ -s "$JOB.gjf" ]] || exit 6
if [[ -e "$JOB.log" || -e polyimide.chk || -e polyimide_polar.chk ]]; then
    echo "Existing output found. Use a new attempt directory." >&2
    exit 7
fi
set -C
g16 < "$JOB.gjf" > "$JOB.log"
rc=$?
printf '%d\n' "$rc" > g16.exit
exit "$rc"
