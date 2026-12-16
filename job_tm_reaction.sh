#!/bin/bash
#SBATCH --job-name=tm_rxn
#SBATCH --partition=par48a
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=14400M
#SBATCH --time=3-00:00:00
#SBATCH --output=job_%j.out
#SBATCH --error=job_%j.err
#SBATCH --mail-user=robeerto.aguiar.ramos@gmail.com
#SBATCH --mail-type=ALL
#
# Resumable TURBOMOLE reaction-path job (harpia, TM 8.0.1): minimum or
# transition-state optimization, analytic Hessian, freeh (scale 1.0).
# Each stage is validated by TEXT and marked in <dir>/.stages/:
#   OPT_OK (GEO_OPT_CONVERGED), FREQ_OK (aoforce "force : all done", no '*'
#   in vibspectrum), THERMO_OK (freeh in a copy), FAILED (with reason).
# Memory rule on harpia: --mem = 900M x cpus-per-task (16 -> 14400M).
#
# Usage:
#   sbatch [--cpus-per-task=N --mem=<900*N>M] job_tm_reaction.sh <dir> <mode>
#   mode: opt | ts | freq | opt-freq | ts-freq
#   Array form: JOBLIST=<file with "dir mode" lines, absolute dirs>
#     sbatch --array=1-K%M job_tm_reaction.sh
set -uo pipefail
ulimit -s unlimited

if [ -n "${JOBLIST:-}" ] && [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
  read -r DIR MODE < <(sed -n "${SLURM_ARRAY_TASK_ID}p" "$JOBLIST")
else
  DIR=${1:?give <dir>}; MODE=${2:?give <mode>}
fi
case $MODE in opt|ts|freq|opt-freq|ts-freq) ;; *) echo "bad mode $MODE"; exit 2;; esac

source /etc/profile.d/modules.sh 2>/dev/null || true
module load modmat/turbomole/8.0.1
export PARA_ARCH=SMP
export PARNODES=${SLURM_CPUS_PER_TASK:-1}
source "$TURBODIR/Config_turbo_env"
export PATH=$TURBODIR/bin/$(sysname):$PATH
export TURBOTMPDIR=/tmp/tm_${SLURM_JOB_ID:-$$}_${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$TURBOTMPDIR"
source ~/skills/global/job_watchdog.sh

cd "$DIR" || exit 2
mkdir -p .stages
fail() { echo "$*" > .stages/FAILED; echo "FAILED $DIR: $*"; exit 1; }
grep -q '^\$scfiterlimit 1500' control || fail "control lacks \$scfiterlimit 1500"
actual -r >/dev/null 2>&1 || true

run_opt() {   # $1 = "" or "-trans"
  [ -f .stages/OPT_OK ] && return 0
  rm -f GEO_OPT_FAILED not.converged .stages/FAILED
  run_watched jobex -ri -c 800 $1 > jobex.out 2>&1; rc=$?
  [ $rc -eq 124 ] && fail "jobex stalled (watchdog)"
  if [ -f GEO_OPT_CONVERGED ]; then touch .stages/OPT_OK
  else fail "jobex: no GEO_OPT_CONVERGED (rc=$rc; see jobex.out, job.last)"; fi
}

run_freq() {
  [ -f .stages/FREQ_OK ] && return 0
  WATCHDOG_IDLE_SEC=7200 run_watched aoforce > aoforce.out 2> aoforce.err; rc=$?
  [ $rc -eq 124 ] && fail "aoforce stalled (watchdog)"
  # TM 8.0.1 success marker is "force : all done" (no "ended normally" banner)
  grep -q "force : all done" aoforce.out || fail "aoforce: no 'all done'"
  grep -q "ended abnormally" aoforce.out aoforce.err && fail "aoforce: ended abnormally"
  grep -q '\*\*\*\*' vibspectrum && fail "aoforce: '*' in vibspectrum (Hessian overflow)"
  # imaginary modes are printed as negative wavenumbers
  awk '$1 ~ /^[0-9]+$/ && $3+0 < 0 {print $1, $3}' vibspectrum > imaginary_modes.txt
  echo "imaginary modes: $(wc -l < imaginary_modes.txt)"
  # a minimum (no TS control) with a real imaginary mode is a saddle: not FREQ_OK
  if ! grep -Eq "itrvec +[1-9]" control && awk "\$2+0 < -50 {f=1} END {exit !f}" imaginary_modes.txt; then
    fail "aoforce: imaginary mode below -50 cm-1 in a minimum (saddle point)"
  fi
  touch .stages/FREQ_OK
}

run_thermo() {
  [ -f .stages/THERMO_OK ] && return 0
  rm -rf thermo_freeh && mkdir thermo_freeh
  cp control coord energy vibspectrum basis auxbasis thermo_freeh/ 2>/dev/null
  cp mos alpha beta thermo_freeh/ 2>/dev/null
  ( cd thermo_freeh && printf '\n1.0\n\nq\n' | freeh > freeh.out 2> freeh.err )
  # "chem.pot." also appears in the footer: require the 298.15 K data row
  grep -A4 "chem.pot." thermo_freeh/freeh.out | grep -q "^ *298\.15" || fail "freeh: no 298.15 K row"
  touch .stages/THERMO_OK
}

case $MODE in
  opt)      run_opt "" ;;
  ts)       run_opt -trans ;;
  freq)     run_freq; run_thermo ;;
  opt-freq) run_opt "";      run_freq; run_thermo ;;
  ts-freq)  run_opt -trans;  run_freq; run_thermo ;;
esac
rm -rf "$TURBOTMPDIR"
echo "DONE $DIR $MODE: $(ls .stages | tr '\n' ' ')"
