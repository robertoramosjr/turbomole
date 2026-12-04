#!/bin/bash
#SBATCH --job-name=tm_fields
#SBATCH --partition=par16
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=7200M
#SBATCH --time=1-00:00:00
#SBATCH --output=fields_%j.out
#SBATCH --error=fields_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# ELF / density / valence-orbital cubes and bond analysis at fixed geometry for
# points of a GOSTSHYP pressure series. Orbital cubes are deleted after use
# (about 10 GB per point while running).
#
# Usage (from the series directory):
#   sbatch ~/work_turbomole/scripts/job_pressure_fields.sh               # all finished points
#   sbatch ~/work_turbomole/scripts/job_pressure_fields.sh DIR GPA       # one directory, as is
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
TOOL="python3 $HOME/work_turbomole/scripts/bond_field_analysis.py"
ROOT=$SLURM_SUBMIT_DIR
status=0

point() {  # point <source dir> <gpa>
  local src=$1 gpa=$2 w=$1/fields
  [ -f $w/DONE ] && { echo "skip $src"; return 0; }
  rm -rf $w; mkdir -p $w
  cp $src/{control,coord,basis,auxbasis,mos} $w/
  $TOOL prepare --dir $w || return 1
  ( cd $w && ridft -proper > proper.out 2> proper.err ) || true
  grep -q "ridft : all done" $w/proper.out || { echo "ridft -proper failed in $w"; return 1; }
  ls $w/*.cub | head -70
  $TOOL analyze --dir $w --gpa $gpa || return 1
  find $w -maxdepth 1 -name '[0-9]*.cub' -delete
  touch $w/DONE
}

cd $ROOT
if [ $# -eq 2 ]; then
  point $1 $2 || status=1
else
  for d in opt-p*gpa*; do
    [ -f $d/.stages/density ] || { echo "$d not finished, skipped"; continue; }
    p=${d#opt-p}; p=${p%%gpa*}
    point $d $((10#$p)) || status=1
  done
fi
exit $status
