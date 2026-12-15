#!/bin/bash
#SBATCH --job-name=t2_tsfreq
#SBATCH --partition=teste,par8
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=00:30:00
#SBATCH --output=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%j.out
#SBATCH --error=/home/rramos/work_turbomole/luminol_onooh/_bench/logs/%x_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# aoforce on the last geometry of the cancelled TS search (1414).
# Usage: sbatch job_ts_freq.sh   -> _bench/ts_hat/pbe0_final/
set -uo pipefail
ulimit -s unlimited
B=/home/rramos/work_turbomole/luminol_onooh/_bench
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
source ~/skills/global/job_watchdog.sh

D=$B/ts_hat/pbe0_final
rm -rf $D; mkdir -p $D
cd $B/ts_hat/pbe0 && cp control coord basis auxbasis alpha beta $D/
cd $D || exit 1
actual -r >/dev/null 2>&1
sed -i '/^\$last/d' control
run_watched aoforce > aoforce.out 2> aoforce.err
grep -q "force : all done" aoforce.out || { echo "FAIL aoforce"; exit 1; }
awk '$0!~/^\$|^#/ && NF>3 && $3+0!=0 {print $3}' vibspectrum | head -4
