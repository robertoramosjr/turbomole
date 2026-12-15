#!/bin/bash
#SBATCH --job-name=t2_cost
#SBATCH --partition=par16,par8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=2-00:00:00
#SBATCH --array=1-6%2
#SBATCH --output=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%A_%a.out
#SBATCH --error=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%A_%a.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# Task 2.3: cost per module (ridft, rdgrad, aoforce) on LH- (lh-_n3, T1
# geometry), def2-TZVP, COSMO-GCM water, one functional per array task.
# Usage: sbatch job_cost_lh.sh   -> _bench/cost/<functional>/COST.txt
set -uo pipefail
ulimit -s unlimited
W=/home/rramos/work_turbomole/luminol_onooh
S=/home/rramos/work_turbomole/scripts
# functional:ri:dispersion:grid
SPECS=(pbe0:rijk:d3bj:m4 b3-lyp:rijk:d3bj:m4 hse06:senex:d3bj:m4 wb97x-d:senex:none:m4 m06-2x:rijk:d3zero:4 wb97m-v:senex:none:m4)
IFS=: read -r f ri d grid <<< "${SPECS[$((SLURM_ARRAY_TASK_ID-1))]}"
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
export TURBOTMPDIR=/tmp/tm_${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID}; mkdir -p "$TURBOTMPDIR"
source ~/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=7200

D=$W/_bench/cost/$f
rm -rf "$D"; mkdir -p "$W/_bench/cost"
python3 $S/setup_reaction_template.py --coord $W/lh-_n3/opt-cosmo_def2-mTZVPP_r2scan-3c/coord --charge -1 \
  --functional $f --basis def2-TZVP --ri $ri --disp $d --grid $grid --scfconv 7 --ricore 2500 \
  --output-dir $D || { echo "FAILED setup $f"; exit 1; }
cd $D
step() {  # $1 program
  s=$(date +%s); run_watched $1 > $1.out 2> $1.err; rc=$?; e=$(date +%s)
  marker=$1; [ $1 = aoforce ] && marker=force
  if grep -q "$marker : all done" $1.out; then st=OK; else st=FAIL; fi
  echo "$1 $st wall_s=$((e-s)) cpus=$PARNODES rc=$rc" >> COST.txt
  [ $st = OK ] || exit 1
}
step ridft
step rdgrad
step aoforce
rm -rf "$TURBOTMPDIR"
