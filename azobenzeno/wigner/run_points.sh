#!/bin/bash
# Excitacoes (ridft + escf) em todos os pontos de Wigner. Uso: run_points.sh <dir> [simultaneos] [threads]
# <dir>/P####/coord + <dir>/_template/{control,basis,auxbasis,mos}. Retomavel (marca P####/DONE).
cd "$1" || exit 1
export PARNODES=${3:-4} OMP_NUM_THREADS=${3:-4}
point() {
  cd "$1" || exit 0
  [ -f DONE ] && exit 0
  cp ../_template/{control,basis,auxbasis,mos} .
  ridft > ridft.out 2>&1
  if grep -q "ridft : all done" ridft.out && ! grep -q "did not converge\|ended abnormally" ridft.out; then
    escf > escf.out 2>&1
  fi
  if grep -q "escf : all done" escf.out 2>/dev/null && [ "$(grep -c 'Excitation energy / eV' escf.out)" -ge 5 ]; then
    touch DONE; rm -f FAILED; echo "$1 ok"
  else
    touch FAILED; echo "$1 FAILED"
  fi
}
export -f point
ls -d P[0-9]* | xargs -P ${2:-10} -I{} bash -c 'point {}' >> progress.log
echo "DONE=$(ls P*/DONE 2>/dev/null | wc -l) FAILED=$(ls P*/FAILED 2>/dev/null | wc -l) total=$(ls -d P[0-9]* | wc -l)"
