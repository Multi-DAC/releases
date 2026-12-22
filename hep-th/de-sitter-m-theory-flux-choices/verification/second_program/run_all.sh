# Runs the second program and records its output in .out files (a few minutes, three processes side by side).
PY=${PY:-python}; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
r() { o=$1; shift; s=$(date +%s); echo "START $(date '+%F %T') cmd: python $*" > "$o"; "$PY" -B "$@" >> "$o" 2>&1; e=$?; echo "DONE exit=$e $(date '+%F %T') total=$(( $(date +%s)-s ))s" >> "$o"; }
r potential.out potential.py & r sectors.out sectors.py & r random_starts.out random_starts.py &
wait
