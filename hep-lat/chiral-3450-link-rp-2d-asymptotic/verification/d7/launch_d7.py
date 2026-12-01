"""Run the six D7 workers in parallel (3 e l x 2 proposals), then write run/ALLDONE."""
import os
import subprocess
import sys
import time

here = os.path.dirname(os.path.abspath(__file__))
run = os.path.join(here, "run")
os.makedirs(run, exist_ok=True)
py = sys.executable
wren = os.path.join(here, "..", "wren-d6", "verify_track1_d6_holonomy_and_d3b.py")  # release copy: was ../wren103/in/
env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
procs = []
t0 = time.time()
for el in ("0.08", "0.3", "1.0"):
    for prop in ("beta", "w0"):
        tag = f"el{el}-{prop}"
        log = open(os.path.join(run, tag + ".log"), "w")
        p = subprocess.Popen([py, "-I", "-B", os.path.join(here, "d7_worker.py"), wren, el, prop,
                              os.path.join(run, tag + ".jsonl")], stdout=log, stderr=subprocess.STDOUT, env=env)
        procs.append((tag, p))
codes = {tag: p.wait() for tag, p in procs}
with open(os.path.join(run, "ALLDONE"), "w") as f:
    f.write(f"DONE {time.time() - t0:.0f}s exit codes {codes}\n")
