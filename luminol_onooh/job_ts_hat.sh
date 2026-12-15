#!/bin/bash
#SBATCH --job-name=t2_ts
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
# Task 2, R2 barrier: gas-phase TS of HC(O)NHNH2 + NO2 -> HC(O)N.NH2 + HONO
# with PBE0-D3(BJ)/def2-TZVP.
#   1) guess with N, H, O frozen (cartesian "f") -> constrained opt
#   2) release, aoforce, jobex -trans following mode 1
#   3) aoforce: exactly one imaginary mode
# Usage: sbatch job_ts_hat.sh   -> _bench/ts_hat/pbe0/RESULT.txt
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
export WATCHDOG_IDLE_SEC=7200 WATCHDOG_POLL_SEC=5

mkdir -p $B/ts_hat && cd $B/ts_hat
python3 $S/luminol_onooh/build_ts_guess.py --output guess.xyz || exit 1
rm -rf pbe0
python3 $S/setup_reaction_template.py --xyz guess.xyz --charge 0 --functional pbe0 --ri rijk --disp d3bj \
  --no-cosmo --scfconv 8 --ricore 2500 --output-dir pbe0 || exit 1
cd pbe0
R=RESULT.txt
die() { echo "FAIL $*" >> $R; exit 1; }
# guess atom order: ... 4 = N(donor), 5 = H(transferred), 9 = O(acceptor)
awk '/^\$coord/{n=0; on=1; print; next} /^\$/{on=0} on{n++; if(n==4||n==5||n==9) {print $0" f"; next}} {print}' coord > coord.f && mv coord.f coord
[ "$(grep -c ' f$' coord)" = 3 ] || die "freeze flags"
run_watched jobex -ri -c 800 > jobex0.out 2>&1
[ -f GEO_OPT_CONVERGED ] || die "constrained opt"
echo "OK constrained opt" >> $R
sed -i 's/ f$//' coord
rm -f GEO_OPT_CONVERGED hessapprox optinfo
for g in grad optinfo hessapprox; do kdg $g >/dev/null 2>&1; done
rm -f gradient
run_watched aoforce > aoforce0.out 2> aoforce0.err
grep -q "force : all done" aoforce0.out || die "aoforce on guess"
echo "guess imaginary: $(awk '$1 ~ /^[0-9]+$/ && $3+0<0 {printf "%s ", $3}' vibspectrum)" >> $R
sed -i 's/^\$statpt/$statpt\n   itrvec 1\n   hssupdate powell/' control
run_watched jobex -ri -trans -c 800 > jobex.out 2>&1
[ -f GEO_OPT_CONVERGED ] || die "jobex -trans"
run_watched aoforce > aoforce.out 2> aoforce.err
grep -q "force : all done" aoforce.out || die "aoforce on TS"
n=$(awk '$1 ~ /^[0-9]+$/ && $3+0<0 {n++} END{print n+0}' vibspectrum)
echo "TS imaginary: $(awk '$1 ~ /^[0-9]+$/ && $3+0<0 {printf "%s ", $3}' vibspectrum)" >> $R
[ $n = 1 ] && echo "OK one imaginary" >> $R || die "$n imaginary modes"
rm -rf "$TURBOTMPDIR"
