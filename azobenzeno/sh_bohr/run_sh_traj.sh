#!/bin/bash
# run_sh_traj.sh <T_dir> <threads> <SEG> <TMAX_fs> : uma trajetória de SH nativo, de ponta a ponta.
#   fase 1: segmentos seg01, seg02... de SEG passos (< 255) até salto ou t >= TMAX_fs
#   fase 2: se saltou, MD em S0 (NS0 passos) em T_dir/s0, escada da v3
# T_dir/seg01 é criado antes por prepare_sh_from_wigner.py. Retomável: segmento sem SEG_OK é descartado (renomeado).
# Conferir resultado por TEXTO (result.txt, run_info.txt), nunca pelo rc.
# Rodar só em shell não interativo (run_watched usa setsid).
set -u
ulimit -s unlimited
T_DIR=$(cd "$1" && pwd) || exit 1
NT=${2:?threads}; SEG=${3:?SEG}; TMAX=${4:?TMAX_fs}; NS0=${NS0:-240}   # frog para no ciclo 256: em outubro 300 pedidos viraram 255 passos
(( NS0 < 250 )) || { echo "NS0=$NS0 >= 250"; exit 1; }
SC=$HOME/work_turbomole/scripts
S=$SC/azobenzeno/sh_bohr
P=$HOME/miniforge3/envs/vasptest/bin/python
export PARNODES=$NT OMP_NUM_THREADS=$NT MKL_NUM_THREADS=$NT PARA_ARCH=SMP
source $HOME/software/turbomole_env.sh
source $HOME/skills/global/job_watchdog.sh
export WATCHDOG_IDLE_SEC=1800 WATCHDOG_GRACE_SEC=600
(( SEG < 250 )) || { echo "SEG=$SEG >= 250"; exit 1; }
cd "$T_DIR"
[ -f result.txt ] && exit 0
log() { echo "$(date '+%F %T') $*" >> "$T_DIR/run_info.txt"; }
log "start host=$(hostname) threads=$NT SEG=$SEG TMAX=$TMAX"
last_t() { awk '/^t=/{t=$0} END{sub(/^t= */,"",t); printf "%.4f", t/41.341373}' "$1"; }
fail=""; hopdir=""
n=1
while :; do
  d=$(printf 'seg%02d' $n)
  if [ -f $d/SEG_OK ]; then
    grep -q 'event: hop' $d/event.yaml 2>/dev/null && { hopdir=$d; break; }
  else
    if [ $n = 1 ]; then
      if [ -f $d/jobex.out ]; then fail=INTERRUPTED_seg01; break; fi   # seg01 parcial: preparar de novo à mão
      cp $d/control $d/control.init
      sed -i "s/^\$nsteps.*/\$nsteps      $SEG/" $d/mdmaster
    else
      [ -d $d ] && mv $d $d.partial_$(date +%s)
      $P $S/next_segment.py $(printf 'seg%02d' $((n-1))) $d --nsteps $SEG >> run_info.txt 2>&1 || { fail=NEXT_SEGMENT; break; }
    fi
    cd $d
    off=$(awk '/^t=/{sub(/^t= */,""); printf "%d", $0/20.6706865+0.5; exit}' mdlog.1)
    ( while sleep 30; do
        if [ -f event.yaml ] && grep -q 'event: hop' event.yaml; then
          hs=$(grep -m1 -A3 'event: hop' event.yaml | grep -m1 -o 'steps: *[0-9]*' | grep -o '[0-9]*')
          [ -n "$hs" ] && [ $off -gt 0 ] && [ $hs -gt $off ] && hs=$((hs - off))   # caso frog conte passos absolutos
          [ -n "$hs" ] && [ "$(grep -c '^t=' mdlog.1)" -ge $((hs + 3)) ] && { touch stop; break; }
        fi
      done ) &
    W=$!
    t0=$(date +%s)
    run_watched jobex -ri -ex -md -c $((SEG + 5)) > jobex.out 2>&1
    rc=$?
    kill $W 2>/dev/null; rm -f stop
    nf=$(grep -c '^t=' mdlog.1)
    log "$d rc=$rc frames=$nf wall=$(( $(date +%s) - t0 ))s t_end=$(last_t mdlog.1)fs"
    cd "$T_DIR"
    [ $rc = 124 ] && { fail=STALLED; break; }
    # o `stop` do vigia (so apos o salto) tambem e lido pelo egrad: se pega o modulo rodando, ele aborta; nao e falha
    tail -20 $d/jobex.out | grep -q 'ended abnormally' &&
      ! { grep -q 'event: hop' $d/event.yaml 2>/dev/null && grep -q 'Found stop file' $d/job.last; } && { fail=ABNORMAL; break; }
    if grep -q 'event: hop' $d/event.yaml 2>/dev/null; then touch $d/SEG_OK; hopdir=$d; break; fi
    (( nf >= SEG + 1 )) || { fail=SHORT; break; }
    touch $d/SEG_OK
  fi
  awk -v t=$(last_t $d/mdlog.1) -v m=$TMAX 'BEGIN{exit !(t >= m - 0.01)}' && break
  n=$((n + 1))
done
$P $S/finalize_traj.py . ${fail:+--fail $fail} >> run_info.txt 2>&1
[ -n "$fail" ] && log "phase1 FAIL=$fail"

if [ -n "$hopdir" ]; then
  for ENTRY in "0 iter300" "2 iter300" "0 damp_shift"; do
    read K PROFILE <<< "$ENTRY"
    [ -d s0 ] && mv s0 s0_prev_$(date +%s)
    $P $SC/prepare_tm_s0_continuation_v3.py $hopdir s0 --nsteps $NS0 --scf-profile $PROFILE --frame-back $K >> run_info.txt 2>&1 || continue
    t0=$(date +%s)
    cd s0
    run_watched jobex -ri -md -c $((NS0 + 5)) > jobex.out 2>&1
    rc=$?
    cd "$T_DIR"
    nf=$(grep -c '^t=' s0/mdlog.1)
    log "s0 K=$K $PROFILE rc=$rc frames=$nf wall=$(( $(date +%s) - t0 ))s"
    (( nf >= NS0 + 1 )) && ! tail -20 s0/jobex.out | grep -q 'ended abnormally' && break
  done
else
  log "phase2 skipped (no hop)"
fi
$P $SC/summarize_sh_traj.py . > result.txt 2>&1
cat result.txt >> run_info.txt
