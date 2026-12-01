"""Lemma W in 2D, the N-scan of lw2 (the refuter ran it as ref/nscan.py and ref/nscan16.py, 11-28 03:12-03:27).

lw2.run(L, N) at N = 32 and 128 for L = 8, 12, 16; N = 64 is out-lw2.log. Run: OPENBLAS_NUM_THREADS=1 python -B lw2n.py > out-lw2n.log
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lw2  # noqa: E402

for L in (8, 12, 16):
    for N in (32, 128):
        lw2.run(L, N)
        sys.stdout.flush()
