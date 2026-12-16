#!/bin/sh
# Clawd's own reruns of lane bealcode's checks (2026-12-15, clock 15:25): high-norm primitives with a fresh seed
# and the gcd_wrap64 mutant; the S7 controls (sa = -1 C1, C2) at full scale and the drop_m1 mutant on the GPU.
PY=python
C2=beal4/checks2
OUT=$C2/clawd_rerun
cd $C2
echo "=== prim_highnorm --n 60 --logn 110 --seed 777"; $PY -I prim_highnorm.py --n 60 --logn 110 --seed 777 > $OUT/prim_seed777.txt 2>&1; echo "exit $?"
echo "=== prim_highnorm --n 60 --logn 110 --seed 777 --mutant gcd_wrap64"; $PY -I prim_highnorm.py --n 60 --logn 110 --seed 777 --mutant gcd_wrap64 > $OUT/prim_seed777_gcdwrap.txt 2>&1; echo "exit $?"
echo "=== gpu_ctl45 base"; $PY -I gpu_ctl45.py > $OUT/gpu_ctl45_base.txt 2>&1; echo "exit $?"; cp gpu_ctl45_base.json $OUT/
echo "=== gpu_ctl45 --mut drop_m1"; $PY -I gpu_ctl45.py --mut drop_m1 > $OUT/gpu_ctl45_drop_m1.txt 2>&1; echo "exit $?"; cp gpu_ctl45_drop_m1.json $OUT/
echo "CLAWD RERUN DONE"
