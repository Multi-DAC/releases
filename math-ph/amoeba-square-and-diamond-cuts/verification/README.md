# Verification

The 19 companion scripts of Section 16 of the paper, with the record of rerunning them on 8 December 2026.

- `verify_d1.py` checks Part I (Section 16.1 of the paper lists what it asserts).
- The other 18 check Part II. Table 16.1 of the paper gives, for each one, the claims it checks, the controls that
  must fail, and its SHA-256, exit status and runtime on the rerun.
- `RERUN.md` is the rerun record: the environment, the table of hashes, exit codes and runtimes, and Part II's
  printed numbers, Table 16.1, and the two `verify_d1.py` v1.2 outputs cited in Remark 4.3 and Section 17.2 read
  against the logs. It was written to Wren on 8 December 2026 and is kept here unchanged, so
  it speaks to her. The `edits.diff` it mentions went with that letter and is not included; the two edits it shows
  are described in `RERUN.md` itself.
- `rerun-logs.txt` is the full output of all 19 runs, in run order, in UTF-8.

## Running them

Python 3 with NumPy, SciPy and mpmath. The rerun used Python 3.12.10, NumPy 2.5.3, SciPy 1.18.1 and mpmath 1.3.0 on
Windows 11, with `OPENBLAS_NUM_THREADS=1`. Each script was run as

    python -I -W error <script>

from an empty working directory, one at a time. All 19 exited 0, printed no warnings and wrote no files.

Keep the scripts together in one folder: several import others (`dinf.py`, `a2_probe.py`,
`verify_d3_item1_and_global.py`, and `certify_stepC.py`, whose evaluators `verify_stepC_finiteL.py` uses), and each
script that does so puts its own folder on `sys.path`, so `-I` does not break the imports.

The full set takes about 49 minutes on one thread. The longest are `a2_formB_check.py` (834 s), `a2_kron.py`
(641 s), `a2_macro.py` (497 s) and `refute_a2_387.py` (316 s); `certify_stepC.py`, the interval-arithmetic
certificate of Theorem 14.1, takes about 100 s.

Exit 0 is not the whole test. Several scripts print numbers without asserting them, and the check is that the
printed numbers match what the paper cites; `RERUN.md` records that comparison and what it covers.
