#!/bin/bash
# Prepare the UHF broken-symmetry SCF after a triplet-instability test (manual 8.4.5: the escf with
# `$start vector generation` writes alpha/beta MOs and $alpha/$beta shells; ridft then converges UHF).
# Copies a finished stability dir into <dst> and removes the instability keywords plus the closed-shell
# MO data groups that conflict with $uhf. Usage:
#   setup_bs_run.sh <stability_dir_with_alpha_beta> <dst>
set -eu
SRC=$(readlink -f "$1"); DST=$2
for f in control coord basis auxbasis alpha beta; do [ -f "$SRC/$f" ] || { echo "missing $SRC/$f"; exit 1; }; done
grep -q '^\$uhfmo_alpha' "$SRC/control" || { echo "no \$uhfmo_alpha in $SRC/control (no instability MOs written)"; exit 1; }
mkdir -p "$DST"; for f in control coord basis auxbasis alpha beta; do cp "$SRC/$f" "$DST/"; done
cd "$DST"
python3 - <<'PY'
drop = ("$scfinstab", "$soes", "$start", "$scfmo", "$closed", "$actual", "$last")
out, skip = [], False
for l in open("control").read().split("\n"):
    if l.startswith("$"):
        skip = l.split()[0] in drop
    if not skip:
        out.append(l)
open("control", "w").write("\n".join(out).rstrip("\n") + "\n")
PY
echo "prepared $DST: $(grep -c '^\$uhf$' control) \$uhf, $(grep -A1 '^\$alpha shells' control | tail -1 | xargs) / $(grep -A1 '^\$beta shells' control | tail -1 | xargs)"
