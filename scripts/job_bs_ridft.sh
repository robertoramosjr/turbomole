#!/bin/bash
#SBATCH -J mc_bs
#SBATCH --partition=par48-x
#SBATCH -t 0-04:00:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH -o slurm_mc_bs_%j.out

# UHF broken-symmetry ridft from the instability MOs (see setup_bs_run.sh). Validates by TEXT.
# Usage: sbatch job_bs_ridft.sh <dir>   (writes BS_DONE with E and <S^2>, or BS_FAILED)
set -u
D=$(readlink -f "${1:?Usage: sbatch $0 <dir>}"); cd "$D" || exit 1
source "${TURBOMOLE_ENV:-$HOME/software/turbomole_env.sh}"
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-48} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-48}
ulimit -s unlimited
export TURBOTMPDIR="${TMPDIR:-/tmp}/tm_bs_${SLURM_JOB_ID:-local}"; mkdir -p "$TURBOTMPDIR"
rm -f BS_DONE BS_FAILED; actual -r > /dev/null 2>&1
echo "$(date '+%F %T') ridft UHF start ($D)"
ridft > ridft_bs.out 2>&1
if grep -q "ridft : all done" ridft_bs.out && ! grep -qi "ended abnormally\|did not converge" ridft_bs.out; then
    E=$(grep "total energy" ridft_bs.out | tail -1 | awk '{print $5}')
    S2=$(grep "<S\*S>" ridft_bs.out | tail -1)
    echo "E_BS=$E  S2: $S2" > BS_DONE
else
    echo "ridft BS FAILED" > BS_FAILED
fi
rm -rf "$TURBOTMPDIR"; echo "$(date '+%F %T') finished: $(ls BS_DONE BS_FAILED 2>/dev/null)"
