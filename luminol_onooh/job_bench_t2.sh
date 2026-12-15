#!/bin/bash
#SBATCH --job-name=t2_bench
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
# Plan luminol-onooh, Task 2 (part 1): gas-phase reference set.
#   1) PBE0-D3(BJ)/def2-TZVP optimization + aoforce of each species
#   2) single points with every candidate functional on those geometries
#   3) CCSD(F12*)(T)/cc-pVTZ-F12 single points
# Resumable; each step validated by TEXT. Usage: sbatch job_bench_t2.sh
set -uo pipefail
ulimit -s unlimited
B=/home/rramos/work_turbomole/luminol_onooh/_bench
S=/home/rramos/work_turbomole/scripts
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
export TURBOTMPDIR=/tmp/tm_${SLURM_JOB_ID:-$$}; mkdir -p "$TURBOTMPDIR"
source ~/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=7200
bad() { echo "FAIL $*"; echo "$*" >> $B/failures.txt; }
# functional:ri:dispersion:grid
FUNCS="pbe0:rijk:d3bj:m4 b3-lyp:rijk:d3bj:m4 hse06:senex:d3bj:m4 wb97x-d:senex:none:m4 m06-2x:rijk:d3zero:4 wb97m-v:senex:none:m4 r2scan-3c:rij:none:m4"
: > $B/failures.txt

while read -r name charge xyz; do
  D=$B/$name/opt_pbe0
  if [ ! -f $D/OPT_OK ]; then
    rm -rf $D; mkdir -p $B/$name
    python3 $S/setup_reaction_template.py --xyz $xyz --charge $charge --functional pbe0 --ri rijk \
      --disp d3bj --no-cosmo --scfconv 8 --ricore 2500 --output-dir $D || { bad "$name setup"; continue; }
    ( cd $D && WATCHDOG_POLL_SEC=5 run_watched jobex -ri -c 800 > jobex.out 2>&1 )
    [ -f $D/GEO_OPT_CONVERGED ] || { bad "$name opt"; continue; }
    ( cd $D && WATCHDOG_POLL_SEC=5 run_watched aoforce > aoforce.out 2> aoforce.err )
    grep -q "force : all done" $D/aoforce.out && touch $D/OPT_OK || { bad "$name aoforce"; continue; }
  fi
  for spec in $FUNCS; do
    IFS=: read -r f ri d grid <<< "$spec"
    basis=def2-TZVP; [ $f = r2scan-3c ] && basis=def2-mTZVPP
    P=$B/$name/sp_$f
    [ -f $P/SP_OK ] && continue
    rm -rf $P
    python3 $S/setup_reaction_template.py --coord $D/coord --charge $charge --functional $f --basis $basis \
      --ri $ri --disp $d --grid $grid --no-cosmo --scfconv 8 --ricore 2500 --output-dir $P || { bad "$name $f setup"; continue; }
    ( cd $P && WATCHDOG_POLL_SEC=5 run_watched ridft > ridft.out 2> ridft.err )
    grep -q "ridft : all done" $P/ridft.out && touch $P/SP_OK || bad "$name $f ridft"
  done
  C=$B/$name/sp_ccsdt-f12
  if [ ! -f $C/SP_OK ]; then
    rm -rf $C
    python3 $S/setup_ccf12_template.py --coord $D/coord --charge $charge --output-dir $C || { bad "$name cc setup"; continue; }
    ( cd $C && WATCHDOG_POLL_SEC=5 run_watched dscf > dscf.out 2> dscf.err && WATCHDOG_POLL_SEC=30 run_watched ccsdf12 > ccsdf12.out 2> ccsdf12.err )
    grep -q "ccsdf12 : all done" $C/ccsdf12.out && touch $C/SP_OK || bad "$name ccsdf12"
  fi
  echo "DONE $name"
done < $B/species_bench.txt
rm -rf "$TURBOTMPDIR"
echo "FINISHED; failures: $(wc -l < $B/failures.txt)"
