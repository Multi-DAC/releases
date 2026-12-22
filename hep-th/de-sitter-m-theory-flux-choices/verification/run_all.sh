# Runs every script and records its output in a .out file. The list of crossings comes first; the rest go side by side.
PY=${PY:-python}; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUTF8=1 PYTHONDONTWRITEBYTECODE=1
r() { o=$1; shift; s=$(date +%s); echo "START $(date '+%F %T') cmd: python $*" > "$o"; "$PY" -B "$@" >> "$o" 2>&1; e=$?; echo "DONE exit=$e $(date '+%F %T') total=$(( $(date +%s)-s ))s" >> "$o"; }
r vref.out vref.py & r prop1_curve.out prop1_curve.py & r prop1_proof.out prop1_proof.py & r nowall_exact.out nowall_exact.py 320 -8.5 6 & r prop2_holder.out prop2_holder.py & r prop2_n2zero.out prop2_n2zero.py & r phi_sup.out phi_sup.py & r k_lowered.out k_lowered.py &
r crossings_1_1_1.out crossings.py 1 1 1 & a=$!; r crossings_1_0_1.out crossings.py 1 0 1 & b=$!; r crossings_1_1_2.out crossings.py 1 1 2 & c=$!; r crossings_3_1_1.out crossings.py 3 1 1 & d=$!
wait $a $b $c $d
r list_shares.out list_shares.py & r windings.out windings.py & for p in smallest others spacing window; do r list_$p.out list_minima.py $p & done
r random_1.out list_minima.py random 1 32 0 & r random_2.out list_minima.py random 2 34 50 & r random_3.out list_minima.py random 3 31 100 & r random_4.out list_minima.py random 4 31 150 &
wait
