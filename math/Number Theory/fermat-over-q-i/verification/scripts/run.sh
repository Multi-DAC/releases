#!/usr/bin/env bash
# usage: bash run.sh <logname> <fermat_gauss args...>   -- one log per run in out/
cd "$(dirname "$0")"
PY="${PY:-python}"
log="out/$1.log"; shift
{ echo "CMD: $PY -I -u fermat_gauss.py $*"; echo "START: $(date)"; echo "SHA256 fermat_gauss.py: $(sha256sum fermat_gauss.py | cut -d" " -f1)"; } > "$log"
"$PY" -I -u fermat_gauss.py "$@" >> "$log" 2>&1
code=$?
echo "END: $(date)" >> "$log"
echo "DONE exit=$code" >> "$log"
tail -n 3 "$log"
