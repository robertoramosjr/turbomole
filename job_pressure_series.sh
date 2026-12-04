#!/bin/bash
#SBATCH --job-name=tm_pressure
#SBATCH --partition=par8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=3-00:00:00
#SBATCH --output=job_%j.out
#SBATCH --error=job_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# GOSTSHYP pressure series (harpia, TURBOMOLE 8.0.1): for each pressure,
# jobex -c 800 -> tight ridft -> density cube + populations -> Bader.
# Each pressure starts from the converged geometry/MOs of the previous one.
# Stages are validated by TEXT and marked in <dir>/.stages; resubmit to resume.
#
# Usage (from the series directory, which holds input.xyz or input.coord):
#   FORMULA=C19H24O3 sbatch ~/work_turbomole/scripts/job_pressure_series.sh 0 10 20 40 60
set -eo pipefail
[ $# -gt 0 ] || { echo "give the pressures in GPa, starting with 0"; exit 1; }
ulimit -s unlimited

source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1 modmat/bader/1.05-intel
export PARA_ARCH=SMP
export PARNODES=$SLURM_CPUS_PER_TASK
source $TURBODIR/Config_turbo_env
export PATH=$TURBODIR/bin/$(sysname):$PATH
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
which ridft jobex bader
SETUP="python3 $HOME/work_turbomole/scripts/setup_pressure_opt.py"
ROOT=$SLURM_SUBMIT_DIR

fail() { echo "FAIL $P GPa: $*"; exit 1; }

prev=""
for P in "$@"; do
  cd $ROOT
  d=$(printf 'opt-p%03dgpa_def2-TZVP_hse06-d3' $P)
  if [ ! -d $d ]; then
    if [ -z "$prev" ]; then
      [ "$P" = 0 ] || fail "series must start at 0"
      if [ -f input.coord ]; then in="--coord input.coord"; else in="--xyz input.xyz"; fi
      $SETUP init $in ${FORMULA:+--formula $FORMULA} --dir $d
    else
      $SETUP pressure --from $prev --dir $d --gpa $P
    fi
  fi
  cd $d; mkdir -p .stages
  if [ ! -f .stages/opt ]; then
    rm -f GEO_OPT_FAILED not.converged
    grep -q '^\$actual' control && actual -r > /dev/null
    t0=$(date +%s)
    jobex -c 800 > jobex.out || true
    [ -f GEO_OPT_CONVERGED ] || fail "geometry not converged (see $d/jobex.out, job.last)"
    echo "opt ok $(($(date +%s)-t0)) s, cycles $(grep -c '^ *[0-9]' energy)" | tee .stages/opt
  fi
  if [ ! -f .stages/density ]; then
    [ -f control.pre_proper ] && cp control.pre_proper control
    ridft > ridft_tight.out 2> ridft.err || true
    grep -q "ridft : all done" ridft_tight.out || fail "ridft"
    cp control control.pre_proper
    $SETUP density --dir . --spacing 0.06 --margin 6.0
    ridft -proper > proper.out 2> proper.err || true
    grep -q "ridft : all done" proper.out || fail "ridft -proper"
    [ -s td.cub ] || fail "no td.cub"
    cp control control.proper
    mv control.pre_proper control
    bader td.cub > bader.out
    [ -s ACF.dat ] || fail "bader"
    if grep -qi "negative amplitude" ridft_tight.out; then echo "WARNING $d: negative GOSTSHYP amplitudes reported"; fi
    tail -4 ACF.dat
    echo ok > .stages/density
  fi
  prev=$d
done
echo "SERIES DONE"
