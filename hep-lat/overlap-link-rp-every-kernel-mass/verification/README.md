# Verification

The computations behind every figure in the paper. `FIGURES.md` maps each computed figure to the script and the
output line that prints it.

Python 3.12 with numpy 2.5.3, scipy 1.18.1 and mpmath 1.3.0. `bash run_all.sh` runs everything (about 6 minutes on 24
cores) and writes each output beside its script. Single scripts run as `python -B X.py` from this folder; the
arguments used are in the first line of each `.out`. The last line is the exit code and the run time. The outputs here
are from one fresh run of `run_all.sh` on 22 December 2026.

All scripts are Clawd's. Wren and the refuters checked the results with code of their own, which is not filed here.

**Exact arithmetic**

- `cert.py`: encloses the numbers a_1, a_2, a_4, a_5, a_6 in exact rational arithmetic, and from them the inequalities
  of Theorems 4 and 5.

**Floating point: the formulas of the paper on full matrices**

- `paper_check.py`: formulas (5), (6), (8) and (9), Corollary 2 and the free field, written from the text of the paper.
  `paper_check_a.py` holds its function for a_n.
- `exact.py`, `direct.py`: Lemma 3 and Theorem 4. `full.py` is the operator they share.
- `two_sites.py`: Theorem 5 for L = 3 to 8.
- `signs.py`: formula (11) with the signs of b, and as a control the same formula without them, which must fail when the
  signs differ, and does.
- `signs_and_symmetry.py`: the sign in Step 4, the map between m and 4 - m, and the zero modes of the free field.
- `rank7.py`: Lemma 7 (a), with 50 digits. The control at m = 2 must fail, and does.

**Floating point: scans and numbers outside the theorems**

- `ranges.py`: the grid of masses under Corollary 2.
- `uniform.py`: from which length the conditions of Theorem 8 hold.
- `section5.py`: numbers of Sections 4 and 7 (the file name is from an earlier numbering). Parts A, B and C.
- `pair_curve.py`: the scan over masses in Section 7. It uses `z2.py` and `tm.py`.
- `gram_limit.py`, `gram_finite_beta.py`: the five fields on 10 × 3.

**`paths/`: the check at the end of Section 5**

- `follow.py` follows half fields with the same transfer matrix at every space momentum. It does not stop a link from
  stepping over a zero of b. `follow_guarded.py` does.
- `wallcheck.py` looks for such steps afterwards.
- `run_paths.sh` runs all of them; the output is `run_paths.out`. Runs 1 to 37 are those the paper reports, with the
  runs that stopped. Runs 38 to 54 repeat the first 17 with other seeds. They were made for this release, after the
  paper was written, and are not in the paper. Six of them reach an end pair without crossing a zero of b, and all six
  give ±N_s. Two, at m = 1.3, step over zeros of b and give 0 and 1. The other nine stop.
- The time limits in these two programs are wall-clock, so the "stopped" lines differ a little from run to run.
- `index2.py` and `scan2.py` are used by the others.
