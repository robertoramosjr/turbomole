#!/bin/bash
#SBATCH -J nf_ctrl
#SBATCH --partition=par48-x
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=48
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH -t 02:00:00
#SBATCH -o slurm_nf_ctrl_%j.out

# CPU control for the Ni NumForce x aoforce(GPU) mismatch (20-46 cm-1, 2026-10-17).
# On Ni(CO)4 (HSE06/def2-SVP, no GPU) for each grid in GRIDS: tight jobex -ri, then
#   aoforce (analytic)  and  NumForce -ri -central (numerical)  from the SAME minimum.
# GPU fp32/fp64 x CPU was already identical on this molecule (gpu_test/nico4).
# Usage: sbatch job_numforce_control.sh <nico4_cpu_dir> <out_dir>
# Result: <out_dir>/<grid>/{aoforce,numforce}/vibspectrum and compare.txt

set -u
ulimit -s unlimited
SRC=$(readlink -f "${1:?nico4 cpu dir with control coord basis auxbasis mos}")
OUT=$(readlink -m "${2:?out_dir}")
GRIDS=${GRIDS:-"m4 m5"}

export PARA_ARCH=SMP PARNODES=${SLURM_CPUS_PER_TASK:-48} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-48}
source "${TURBOMOLE_ENV:-$HOME/software/turbomole_env.sh}"
unset TM_GPGPU

echo "=== $(date) node $(hostname) job ${SLURM_JOB_ID:-none} grids: $GRIDS ==="
mkdir -p "$OUT"
for g in $GRIDS; do
    W="$OUT/$g"; mkdir -p "$W"
    cp -p "$SRC"/{control,coord,basis,auxbasis,mos} "$W"/
    cd "$W" || exit 1
    sed -i -e '/^\$gpgpu/d' -e "s/^\( *gridsize *\).*/\1$g/" control
    # control vem de um aoforce: $hessian/$vibrational* fazem o statpt ler Hessiana zerada (27 autov. nulos) e nao mover (1878799)
    awk '/^\$/ {skip = ($1 ~ /^\$(dipgrad|hessian|hessapprox|vibrational|nvibro|optinfo|last|actual)$/)} !skip' control > control.new && mv control.new control
    grep -q '^\$denconv' control || sed -i '/^\$end/i \$denconv 1d-7' control
    export TURBOTMPDIR="${TMPDIR:-/tmp}/tm_nfctrl_${SLURM_JOB_ID:-local}_${g}_$$"; mkdir -p "$TURBOTMPDIR"
    echo "--- $g: jobex $(date +%T)"
    jobex -ri -c 100 -gcart 5 -energy 8 > jobex.out 2>&1
    [ -f GEO_OPT_CONVERGED ] || { echo "FAIL $g: jobex not converged"; rm -rf "$TURBOTMPDIR"; continue; }
    echo "--- $g: aoforce $(date +%T)"
    mkdir -p aoforce; cp -p control coord basis auxbasis mos gradient aoforce/ 2>/dev/null
    ( cd aoforce && aoforce > aoforce.out 2>&1 )
    echo "--- $g: NumForce $(date +%T)"
    mkdir -p numforce_run; cp -p control coord basis auxbasis mos gradient numforce_run/
    ( cd numforce_run && NumForce -ri -central > numforce.out 2>&1 )
    rm -rf "$TURBOTMPDIR"
done

{
    echo "# grid  mode  aoforce_cm-1  numforce_cm-1  diff(num-ana)"
    for g in $GRIDS; do
        a="$OUT/$g/aoforce/vibspectrum"; n="$OUT/$g/numforce_run/vibspectrum"
        [ -f "$a" ] && [ -f "$n" ] || { echo "$g: missing vibspectrum"; continue; }
        paste <(awk '$1 ~ /^[0-9]+$/ && NF>=5 {print $1, $3}' "$a") <(awk '$1 ~ /^[0-9]+$/ && NF>=5 {print $3}' "$n") \
            | awk -v g="$g" '$2+0>1 || $3+0>1 {printf "%s %3d %9.2f %9.2f %7.2f\n", g, $1, $2, $3, $3-$2}'
    done
} > "$OUT/compare.txt"
echo "=== done $(date): $OUT/compare.txt ==="
