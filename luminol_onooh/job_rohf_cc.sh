#!/bin/bash
#SBATCH --job-name=t2_rohfcc
#SBATCH --partition=par16,par8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=1-00:00:00
#SBATCH --output=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%j.out
#SBATCH --error=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# CCSD(F12*)(T) with a ROHF reference for the radicals of the benchmark set,
# to measure the effect of UHF spin contamination on the reference.
# Usage: sbatch job_rohf_cc.sh   (writes _bench/<species>/sp_ccsdt-f12-rohf/)
set -uo pipefail
ulimit -s unlimited
B=/home/rramos/work_turbomole/luminol_onooh/_bench
S=/home/rramos/work_turbomole/scripts/luminol_onooh
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
export TURBOTMPDIR=/tmp/tm_${SLURM_JOB_ID:-$$}; mkdir -p "$TURBOTMPDIR"
source ~/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=7200
for s in oh_rad no2_rad fh_rad; do
  SRC=$B/$s/sp_ccsdt-f12
  D=$B/$s/sp_ccsdt-f12-rohf
  rm -rf $D; mkdir -p $D
  cp $SRC/{control,coord,basis,auxbasis,alpha,slater-gauss.dat} $D/ 2>/dev/null
  cd $D || continue
  python3 $S/uhf_to_rohf.py . || { echo "FAIL $s convert"; continue; }
  cp control control.base
  ok=0
  for v in 1 2; do   # manual 6.1 (line 4621): open shells, orbital shift closedshell ~1.0
    cp control.base control
    sed -i -e 's/^\$scfdamp.*/$scfdamp   start=5.000  step=0.050  min=0.500/' \
           -e 's/^\$scforbitalshift.*/$scforbitalshift  closedshell=1.0/' control
    [ $v = 2 ] && sed -i '/^\$scfdiis/d' control
    WATCHDOG_POLL_SEC=5 run_watched dscf > dscf.out 2> dscf.err
    if grep -q "dscf : all done" dscf.out && ! grep -q -i -E "did not converge|cannot be satisfied" dscf.out; then ok=1; echo "$s ROHF converged with variant $v"; break; fi
  done
  [ $ok = 1 ] || { echo "FAIL $s dscf not converged"; continue; }
  WATCHDOG_POLL_SEC=30 run_watched ccsdf12 > ccsdf12.out 2> ccsdf12.err
  grep -q "ccsdf12 : all done" ccsdf12.out || { echo "FAIL $s ccsdf12"; continue; }
  echo "DONE $s"
done
rm -rf "$TURBOTMPDIR"
echo FINISHED
