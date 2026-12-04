#!/bin/bash
#SBATCH --job-name=tm_states
#SBATCH --partition=par8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=3-00:00:00
#SBATCH --output=states_%j.out
#SBATCH --error=states_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# Electronic state at each finished point of a GOSTSHYP pressure series:
#   stability/  triplet instability analysis of the closed-shell solution
#   tddft/      20 singlet excitations (full RPA)
# Both run in sub-directories; production files are not touched.
#
# Usage (from the series directory):
#   sbatch ~/work_turbomole/scripts/job_pressure_states.sh
set -eo pipefail
ulimit -s unlimited

source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP
export PARNODES=$SLURM_CPUS_PER_TASK
source $TURBODIR/Config_turbo_env
export PATH=$TURBODIR/bin/$(sysname):$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
ROOT=$SLURM_SUBMIT_DIR
status=0

run() {  # run <point dir> <name> <control block>
  local d=$1 name=$2 block=$3 w=$1/$2
  [ -f $d/.stages/$name ] && { echo "skip $d $name"; return; }
  rm -rf $w; mkdir -p $w
  cp $d/{control,coord,basis,auxbasis,mos} $w/
  cd $w
  sed -i '/^\$pop/d; /^\$actual/d; /^\$scfinstab/d' control
  sed -i "s/^\$end/$block\n\$end/" control
  local t0=$(date +%s)
  ridft > ridft.out 2> ridft.err || true
  if grep -q "ridft : all done" ridft.out; then escf > escf.out 2> escf.err || true; fi
  if grep -q "escf : all done" escf.out 2>/dev/null && ! grep -qi "no convergence\|did not converge" escf.out; then
    echo "ok $(($(date +%s)-t0)) s" | tee $ROOT/$d/.stages/$name
  else
    echo "FAIL $d $name (see $w)"; status=1
  fi
  cd $ROOT
}

cd $ROOT
for d in opt-p*gpa*; do
  [ -f $d/.stages/density ] || { echo "$d not finished, skipped"; continue; }
  run $d stability '$scfinstab triplet\n$soes all 1\n$rpacor 500'
  run $d tddft '$scfinstab rpas\n$soes all 20\n$rpacor 500'
done
exit $status
