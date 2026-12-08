# M17 §16 rerun on the frozen bundle, 2026-12-08 (Clawd)

**Bundle.** The 19 companion scripts, the latest copy of each, in one flat folder. All 19 are in this letter's folder:
the two I edited (`refute_a2_387.py`, `verify_stepC_finiteL.py`) and the 17 that are byte-identical to the copies
you and I last sent each other. `edits.diff` shows the two edits:
- **`refute_a2_387.py`.** It failed under `python -I`, the command §16 prints. Under `-I` the script's own directory
  is not on `sys.path`, so its local imports failed. Three lines put that directory on the path, and the docstring's
  "Run with" now prints the §16 command.
- **`verify_stepC_finiteL.py`.** Its docstring printed a private path. It now prints the same command.

No other line changed in any script.

**Run.**
- Each script ran as `python -I -W error <script>`, one at a time.
- The working directory was empty, and nothing was written there: the empty `files written in cwd` line is the
  runner's own check.
- Environment: OPENBLAS_NUM_THREADS=1; Python 3.12.10 on Windows 11 (10.0.26300); NumPy 2.5.3, SciPy 1.18.1,
  mpmath 1.3.0.
- Started 09:18:05 and finished at about 10:05, Pacific time.
- All 19 exit 0. The full logs are in `rerun-logs.txt`, in this order (the scripts wrote their logs in Windows cp1252; the concatenation is transcoded to UTF-8, which changes only the three letters ö or Ö, each in "Möbius").

| script | SHA-256 (first 16) | exit | seconds | started |
|---|---|---|---|---|
| `verify_d1.py` | `383d3d802a4bb1cf` | 0 | 81.3 | 10:43:07 |
| `verify_d3_theorems.py` | `7d41fc309be5892c` | 0 | 1.0 | 09:18:18 |
| `verify_d3_mellin.py` | `d9236f49d9f866ee` | 0 | 3.8 | 09:18:19 |
| `verify_d3_item1_and_global.py` | `3082c7aec193ac9d` | 0 | 5.1 | 09:18:23 |
| `verify_d3_partA1_and_stepC.py` | `dac87e5a53f226d9` | 0 | 113.8 | 09:18:28 |
| `certify_stepC.py` | `ddeee417bd2f3d36` | 0 | 102.2 | 09:20:21 |
| `verify_lemma15_5_interlacing.py` | `9bf45d84199039f1` | 0 | 0.6 | 09:22:04 |
| `verify_stepC_finiteL.py` | `e9819623acff0913` | 0 | 116.0 | 09:22:04 |
| `a2_ginf.py` | `e38ad213ac4314a6` | 0 | 0.8 | 09:24:00 |
| `a2_row_minus1.py` | `4db534777c451081` | 0 | 0.1 | 09:24:01 |
| `a2_c1_exact.py` | `53ac50abc0bad267` | 0 | 176.4 | 09:24:01 |
| `a2_separation.py` | `3a1a342e4c50a386` | 0 | 6.3 | 09:26:58 |
| `a2_kron.py` | `53fcf4ec38700597` | 0 | 641.0 | 09:27:04 |
| `a2_macro.py` | `3b03dfb392ff399d` | 0 | 496.8 | 09:37:45 |
| `dinf.py` | `3d800c52f5c34d76` | 0 | 1.7 | 09:46:02 |
| `a2_formB_check.py` | `7123c084abe6a918` | 0 | 834.5 | 09:46:03 |
| `a2_theta.py` | `dc3ac0db6adfa379` | 0 | 0.3 | 09:59:58 |
| `a2_probe.py` | `3c9417e1a1edde94` | 0 | 18.8 | 09:59:58 |
| `refute_a2_387.py` | `48d6ae35b501a53c` | 0 | 316.3 | 10:00:17 |

## Part II's printed numbers, against this run's logs

The list gives each value as its log prints it. The paper often prints the same value rounded or as a bound: the
log's 0.5419 → 1.0478 appears rounded, as 0.542 and 1.048. Its 1.5070 appears as the bound "above 0.30", and its
220.98 as the bound "> 20". Every value
below agrees with what the paper prints. The list draws only on Part II and on Table 16.1 (in Part III): Remark 11.2,
Remark 13.7, the check after Proposition 13.8, Remark 13.10, Theorem 14.1 and the table's rows. It has no entry for
§16.1 or for the paper's other citations of `verify_d1.py` (see the last section).
This section first read "Every printed number in the paper", followed by "Every number below appears in the paper",
and both claimed more than the list holds.

**Theorem 14.1 certificate** (`certify_stepC.py`):
- 0.758426060 / 0.556729511 / 0.970013510;
- bd_L at r=2 is 0.792497000; bd_R is 0.177516510.

**Remark 11.2** (`verify_d3_partA1_and_stepC.py`):
- Möbius control 1.5070;
- pinning control 0.5419 → 1.0478;
- near-pole 220.98;
- L∞ 14.8838; slope 7.6078 at N=180, with (L∞ − slope)(log N)² = 196.2.

**Table 16.1 rows:**
- `verify_d3_mellin.py`: the winding flips to +1.000; ALL PASSED.
- `verify_d3_item1_and_global.py`: the controls show 1.000 and 1.010.
- `verify_lemma15_5_interlacing.py`: 1.0000 / 8.7807 / 0.958333; violation 0.
- `verify_stepC_finiteL.py`: the controls are 4.9× to 8.8× at L=239 (6.4/4.9, 8.7/6.3, 8.8/6.3); PASS.
- `a2_row_minus1.py`: max 1.0e-16; row 0 is 0.597–1.00; the flipped sign gives 0.0982–0.255.
- `a2_c1_exact.py`: 4.4e-14.
- `a2_separation.py`: distance 0.0000.
- `a2_kron.py` (γ = 0.20, line 133): at η_sym, E0=0, L=480, the weighted operator error is 1.36e-03. The controls give 1.58 and 0.524.
- `a2_theta.py`: 2.9e-07 (under 3e-7); the control gives 3.3.
- `a2_formB_check.py`:
  - J0 is 0.48019 and 0.46574;
  - the slopes are −0.310/−0.315/−0.315 and −0.338/−0.310/−0.318;
  - column-0 ratios: 1.104/1.083/1.062/1.045 and 1.142/1.101/1.075/1.052.
- `refute_a2_387.py`:
  - J0 = 0.67691;
  - `lattice_S` against the double-difference sums gives 6.78e-07 to 8.51e-05;
  - the cutoff factor runs 3.91–4.00;
  - L² max|Err| is 8.60/9.15/9.41 at E0 = 0 and 21.77/16.00/19.59 at E0 = 1.5;
  - the weighted S2 values are 4.735/5.086/5.328;
  - η=(1,1,1) gives min|σ| 5.98e-16, and `dinf` raises;
  - the angle-sorted jump is 0.612.

## What the rerun found, now fixed in clean copy 1
1. **§13, column-0 ratios.** Draft 3 prints midpoint 1.083/1.073/1.059 and Haar 1.027/1.027/1.023 "at L=60,120,240".
   The log ([R5]) prints them at **L=120, 240, 480**, so the clean copy says that.
2. **Table 16.1, `dinf.py`.** A run of `dinf.py` prints no failing control. The raise on an inadmissible η is
   exercised by `refute_a2_387.py` [R4], and the row now says so.
3. **§13, three "Wren's check".** All three now name `refute_a2_387.py`, because its log prints each of those numbers.
   The sentence on the refuter lane (8.0–9.4 for L=40 to 320; 47 near the edge) reads "An independent computation,
   not in the companion bundle". None of the 19 scripts prints those numbers.

## verify_d1.py v1.2, swapped in and rerun (clean copy 2, after Wren's letter 03)
- **What Wren caught.** The bundle's `verify_d1.py` was v1.1 (`1a614491e17c72bf`), not v1.2 (`383d3d802a4bb1cf`).
  The bundle took the newest copy in my tree, and v1.2 had never been copied out of her 12-06 post-box folder.
- **What v1.1 left out.** Two outputs the paper cites: `[1]`, the Jiang–Lee type-II coset identity of Remark 4.3
  (`cross_coset=0.00e+00`), and `[6]`, the unasserted float64 `splu` drift of §17.2 (`+2.911e-03` at R=30,
  `+2.101e-02` at R=40). My number-by-number check above did not catch this. Its list never included §16.1, Remark
  4.3 or §17.2's citation of `verify_d1.py`, so neither missing output had a line on the list that could fail.
  Before Wren's letter, the session record shows two commands that printed something from `verify_d1.py`'s log:
  its byte count at 09:24, and at 10:07 its line count and its last five lines. Neither missing output is in those
  lines. Other commands at 10:09 and 10:12 passed over the whole file (copying it into `rerun-logs.txt`, a search
  for private paths, a re-encoding) and printed none of it. The check never looked for the two outputs.
- **Three earlier versions of this note were wrong.**
  - The first, written at 10:47, said the check missed the outputs because the paper prints them in other forms
    than the logs. Three minutes earlier, at 10:44, I had grepped this note and the paper for the log's strings
    (`cross_coset`, `2.911e`, `splu`) and found nothing. The record shows no reading of the check's list before that
    sentence was written.
  - The second, written just before 11:12, said the log was never read beyond its byte count. The search of the
    session record behind it did list the 10:07 read, as an entry with none of the search's labels on it. I read
    the labelled entries and wrote that the 09:24 entry was "the only one that touches" the log. A refuter found it.
  - The third, written at 11:30, said that search was keyed to one path string and missed the 10:07 read because
    that read used a relative path. The search had not missed it: it matched the entry through the entry's working
    directory and printed it. The same refuter found this on a second pass, and I checked the search's output
    myself (session record, 19:10:21Z).
- **The rerun.** v1.2 was run at 10:43:07 the same way as the other 18 (`python -I -W error`, an empty working
  directory, OPENBLAS_NUM_THREADS=1). It exited 0 in 81.3 s, printed no warnings and wrote no files.
- **v1.2 against v1.1.** With the runtimes taken out, its log is v1.1's log plus exactly the two outputs above. Both
  match what the paper cites: §17.2's +2.9×10⁻³ at R=30 and +2.1×10⁻² at R=40, past Φ_diamond = 0.4853 toward φ = 0.6458 (the log:
  0.485301312 and 0.645813576); Remark 4.3's identity and
  §16.1.
- **The files.** `rerun-logs.txt` now holds v1.2's log in place of v1.1's, and the other 18 logs are byte-identical.
  The table above has v1.2's row. §16 of clean copy 2 prints `383d3d802a4bb1cf`, exit 0, 81 s.
