#!/bin/bash
#SBATCH --job-name=t1_xtb
#SBATCH --partition=teste
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=00:30:00
#SBATCH --output=/home/rramos/work_turbomole/luminol_onooh/_insumos/xtb_%j.out
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
# T1 tautomer/conformer pre-screen: xtb GFN2 --opt --alpb water on every species.
# Usage: sbatch run_xtb_prescreen.sh   (reads species.csv; writes xtb/<name>/, xtb_energies.csv)
set -uo pipefail
ulimit -s unlimited
B=/home/rramos/work_turbomole/luminol_onooh/_insumos
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
XTB=$TURBODIR/bin/em64t-unknown-linux-gnu/xtb
export OMP_NUM_THREADS=1 OMP_STACKSIZE=4G
source ~/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=600 WATCHDOG_GRACE_SEC=120 WATCHDOG_POLL_SEC=2
cd $B
[ -s xtb_energies.csv ] || echo "name,charge,mult,energy_Eh,status" > xtb_energies.csv
tail -n +2 species.csv | tr -d '\r' | while IFS=, read -r name formula charge mult role xyz dir; do
  grep -q "^$name,.*,OK$" xtb_energies.csv && continue
  mkdir -p xtb/$name; cd xtb/$name
  run_watched $XTB $B/$xyz --opt tight --alpb water --chrg $charge --uhf $((mult-1)) > xtb.out 2>&1 < /dev/null
  e=$(awk '/TOTAL ENERGY/{v=$4} END{print v}' xtb.out)
  st=FAIL; grep -q "GEOMETRY OPTIMIZATION CONVERGED" xtb.out && [ -s xtbopt.xyz ] && st=OK
  echo "$name,$charge,$mult,${e:-NA},$st" >> $B/xtb_energies.csv
  cd $B
done
echo DONE
