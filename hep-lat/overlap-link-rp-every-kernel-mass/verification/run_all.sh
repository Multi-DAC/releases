# Runs every script and records its output in a .out file: first line the command, last line the exit code and the run time.
# About 6 minutes on 24 cores; up to 30 processes side by side. The Python command can be given as PY=...
PY=${PY:-python}; export PY OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
r() { o=$1; shift; s=$(date +%s); echo "START $(date '+%F %T') cmd: $*" | sed "s#$PY#python#" > "$o"; "$@" >> "$o" 2>&1; e=$?; echo "DONE exit=$e $(date '+%F %T') total=$(( $(date +%s)-s ))s" >> "$o"; }
for s in cert exact direct paper_check ranges pair_curve two_sites gram_limit signs_and_symmetry gram_finite_beta; do r $s.out "$PY" -B $s.py & done
r section5_A.out "$PY" -B section5.py A & r section5_B.out "$PY" -B section5.py B &
( for g in 16 24 30; do r section5_C$g.out "$PY" -B section5.py C $g; done ) &
r uniform.out "$PY" -B uniform.py 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95 &
r rank7.out "$PY" -B rank7.py 0.1 0.4 a 0.7 1.0 1.2 1.4 1.7 1.9 b 3.3 2.0 &
for s in 1 2 3; do r signs_seed$s.out "$PY" -B signs.py $s & done
( cd paths; r run_paths.out bash run_paths.sh ) &
wait
