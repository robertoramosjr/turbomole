#!/bin/bash
# run_one_sh.sh <dir> <threads> : roda jobex SH num diretório de trajetória (um segmento), sob watchdog.
# Escreve <dir>/run_info.txt (rc, wall s). rc 124 = travou (STALLED).
cd "$1" || exit 1
T=${2:-4}
export PARNODES=$T OMP_NUM_THREADS=$T MKL_NUM_THREADS=$T PARA_ARCH=SMP
source $HOME/software/turbomole_env.sh
source $HOME/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=${WATCHDOG_IDLE_SEC:-1800} WATCHDOG_GRACE_SEC=${WATCHDOG_GRACE_SEC:-600}
NS=$(awk '$1=="$nsteps"{print $2}' mdmaster)
t0=$(date +%s)
run_watched jobex -ri -ex -md -c $((NS+5)) > jobex.out 2>&1
rc=$?
echo "rc=$rc wall=$(( $(date +%s)-t0 )) s T=$T host=$(hostname)" > run_info.txt
exit $rc
