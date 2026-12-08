#!/bin/bash
#SBATCH -J mc_bsopt
#SBATCH --partition=par48-x
#SBATCH -t 1-00:00:00
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH -o slurm_mc_bsopt_%j.out

# Geometry re-optimization (jobex) of the UHF broken-symmetry solution, starting from the BS MOs
# (alpha/beta from setup_bs_run.sh). Validates by TEXT. Usage: sbatch job_bs_jobex.sh <dir> [max_cycles]
# Writes BSOPT_DONE (GEO_OPT_CONVERGED) or BSOPT_FAILED (cycle cap -> restartable: resubmit).
set -u
D=$(readlink -f "${1:?Usage: sbatch $0 <dir> [max_cycles]}"); cd "$D" || exit 1
CYC=${2:-80}
source "${TURBOMOLE_ENV:-$HOME/software/turbomole_env.sh}"
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-48} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-48}
ulimit -s unlimited
export TURBOTMPDIR="${TMPDIR:-/tmp}/tm_bsopt_${SLURM_JOB_ID:-local}"; mkdir -p "$TURBOTMPDIR"
rm -f BSOPT_DONE BSOPT_FAILED; actual -r > /dev/null 2>&1
echo "$(date '+%F %T') jobex -c $CYC start ($D)"
jobex -c "$CYC" > jobex.out 2>&1
if [ -f GEO_OPT_CONVERGED ]; then
    echo "E=$(grep 'total energy' job.last | tail -1 | awk '{print $5}')  $(grep '<S\*S>' job.last | tail -1)" > BSOPT_DONE
else
    echo "no GEO_OPT_CONVERGED after $CYC cycles (last: $(tail -2 energy | head -1))" > BSOPT_FAILED
fi
rm -rf "$TURBOTMPDIR"; echo "$(date '+%F %T') finished: $(ls BSOPT_DONE BSOPT_FAILED 2>/dev/null)"
