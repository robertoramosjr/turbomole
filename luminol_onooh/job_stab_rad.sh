#!/bin/bash
#SBATCH --job-name=t3_stab
#SBATCH --partition=par8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=06:00:00
#SBATCH --output=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%j.out
#SBATCH --error=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# Gate de estabilidade UKS (regra 7) dos radicais da T3, M06-2X/def2-TZVP COSMO.
# Cópia stab_m062x/ do opt convergido; escf com $scfinstab urpa + $soes all 1.
# Uso: sbatch job_stab_rad.sh "<esp1> <esp2> ..."   (default: os 5 radicais)
set -uo pipefail
ulimit -s unlimited
R=/home/rramos/work_turbomole/luminol_onooh
SPEC=${1:-"oh_rad no2_rad co3_rad- lh_rad_n2 l_rad-"}
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
export TURBOTMPDIR=/tmp/tm_${SLURM_JOB_ID:-$$}; mkdir -p "$TURBOTMPDIR"
source ~/skills/global/job_watchdog.sh
for s in $SPEC; do
  P=$R/$s/opt-cosmo_def2-TZVP_m06-2x; D=$R/$s/stab_m062x
  [ -f $P/.stages/OPT_OK ] || { echo "$s: sem OPT_OK"; continue; }
  rm -rf $D; cp -r $P $D; cd $D || continue
  rm -rf .stages thermo_freeh; mkdir .stages
  sed -i "/^\$scfinstab/d;/^\$soes/d" control
  sed -i "s/^\$end/\$scfinstab urpa\n\$soes all 1\n\$end/" control
  actual -r >/dev/null 2>&1 || true
  WATCHDOG_IDLE_SEC=7200 run_watched escf > escf.out 2> escf.err; rc=$?
  if [ $rc -eq 124 ]; then echo "stalled" > .stages/FAILED; echo "$s STALL"; continue; fi
  if grep -q "escf : all done" escf.out; then touch .stages/ESCF_DONE; echo "$s escf done"
  else echo "$s escf FAIL rc=$rc"; echo escf > .stages/FAILED; fi
done
