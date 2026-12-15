#!/bin/bash
#SBATCH --job-name=t2_uhfchk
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
# Test whether the UHF reference of a coupled-cluster run is the lowest solution:
# converge PBE0 orbitals in the same basis, then restart UHF from them.
# Usage: sbatch job_uhf_check.sh <species>   (writes _bench/<species>/uhf_check/)
set -uo pipefail
ulimit -s unlimited
B=/home/rramos/work_turbomole/luminol_onooh/_bench
source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
source ~/skills/global/job_watchdog.sh

SRC=$B/${1:?species}/sp_ccsdt-f12
D=$B/$1/uhf_check
rm -rf $D; mkdir -p $D
cp $SRC/{control,coord,basis,auxbasis,alpha,beta} $D/ 2>/dev/null
cd $D || exit 1
sed -i 's/^\$end/$dft\n   functional pbe0\n   gridsize m4\n$end/' control
run_watched dscf > ks.out 2> ks.err
grep -q "dscf : all done" ks.out || { echo "FAIL ks"; exit 1; }
sed -i '/^\$dft/,+2d' control
run_watched dscf > uhf.out 2> uhf.err
grep -q "dscf : all done" uhf.out || { echo "FAIL uhf"; exit 1; }
for f in $SRC/dscf.out uhf.out; do
  echo "$f: $(grep -E '\|  total energy' $f | tail -1 | awk '{print $5}') S2=$(grep '<S\*S>' $f | tail -1 | awk '{print $NF}')"
done
