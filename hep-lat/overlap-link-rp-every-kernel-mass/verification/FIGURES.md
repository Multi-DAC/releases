# Every computed figure in the paper, and the output line that prints it

All scripts are in this folder. Each output was made by a fresh run of `run_all.sh` on 22 December 2026, with Python
3.12, numpy 2.5.3, scipy 1.18.1 and mpmath 1.3.0. The first line of each `.out` is the command and the last is the exit
code and run time. Line numbers count that first line as line 1.

| Paper | Figure | Script, output line |
|---|---|---|
| s3, under Corollary 2 | grid of masses from 0.483 (6 × 1), 0.307 (8 × 1), 0.1395 (16 × 1), 0.0555 (40 × 1) to 1.9995 | `ranges.out` lines 2, 3, 6, 8, column "both" (both conditions (i) and (ii)) |
| s4 | a_2 = 3.25863240246, a_4 = 12.8174713975, a_5 = 25.4816251155, a_6 = 50.4923164728 | `cert.out` lines 3 to 6, in exact rational arithmetic; again in floating point in `exact.out` lines 5, 7, 8, 9 |
| s4, Theorem 4 (a) | (1.825)^N_f; 2 a_5^4/(4^6 a_2^4) = 1.8257… | `cert.out` line 7, "2x: 1.82573…" |
| s4, Theorem 4 (b) | (1.0065)^N_f; a_5^2/(a_4 a_6) = 1.00329… | `cert.out` line 8 |
| s4, after Theorem 4 | r = 2.2354 for N_f = 1 | `direct.out` line 3 |
| s4, after Theorem 4 | r = 2.3044, 2.3486, 2.3751, 2.4087 for L = 4, 5, 6, 16 | `direct.out` lines 13, 14, 15, 19; again in `section5_B.out` line 5 |
| s4, proof of Theorem 5 | 0.91286… for L = 3 and 0.87958… for L = 4 | `cert.out` lines 7 and 9: 0.912866…, and 1.75917790…/2 = 0.879588… |
| s4, after Theorem 5 | r∞ = 3.3664 for L = 3, 3.4604 for L = 4 | `two_sites.out` lines 2 and 4 |
| s4, after Theorem 5 | r = 2.35, 3.24, 3.35, 3.36, 3.37, 3.37 at β = 0, 1, 2, 4, 8, 16; the first uncertain by about 0.02 | `section5_C30.out` line 2. The same on coarser grids: `section5_C16.out` and `section5_C24.out` line 2 (2.3412 and 2.347 at β = 0) |
| s5, "A check in floating point" | eight cases with N_s = 2, 3, 4 and m from 0.4 to 1.6: end values ±N_s for 1500 sets of links, 0 along the path | `paths/run_paths.out`, under the headers `follow.py` 2 0.7 8 1; 3 0.7 12 1; 4 0.7 16 1; 2 1.6 14 4; 2 0.4 14 5; 2 0.4 20 10; `follow_guarded.py` 2 1.0 14 5; 2 1.1 14 12. The arguments are N_s, m, L, seed |
| s5, same | six cases with 3.1 ≤ m ≤ 3.6 | same file, `follow_guarded.py` 2 3.3 8 1; 2 3.6 14 2; 3 3.3 12 3; 3 3.2 15 4; 3 3.4 12 6; 3 3.1 14 8 |
| s5, same | "at least 0.98 π" | the condition for "OK" in `paths/follow.py` and `paths/follow_guarded.py`. The smallest turn among the fourteen cases is 176.4 degrees, 0.98 π |
| s5, same | three paths at m = 1.3 that stepped over a zero of b, with end values 0, 1 and 3 | same file, `follow.py` 2 1.3 12 1; 2 1.3 16 2; 3 1.3 20 6. The steps over zeros are counted at the end of the file, under `wallcheck.py` |
| s5, same | formula (11) agrees with the full matrix to 2 × 10⁻¹⁰, along these paths | same file, "formula - 1: largest" under each header |
| s5, same | the same at m = 1.4, 1.6 and 1.7 with different signs | `signs_seed1.out` line 15 has the largest error, 1.7e-10; also `signs_seed2.out` and `signs_seed3.out` |
| s6, after Theorem 8 | lengths from which the conditions hold: every L from 3 to 62 at m = 0.6 and 0.7; from 4, 5, 6, 7, 10, 20 at m = 0.8, 0.5, 0.4, 0.3, 0.2, 0.1; from 5 and 6 at m = 0.9 and 0.95 | `uniform.out` lines 7 and 8; 9, 6, 5, 4, 3, 2; 10 and 11 |
| s7, "Other masses" | r > 1 from m = 0.001 to 1.908; largest 7.82 at m = 0.859 | `pair_curve.out` lines 2 to 4 |
| s7, "Other masses" | 1.007, 4.02, 1.01 at m = 0.1, 0.7, 1.9 | `pair_curve.out` line 5 |
| s7, "Other masses" | r = 1.00002 for the pair of [5] at m = 0.7 | `section5_A.out` line 5 |
| s7, "Other masses" | plaquettes within 0.1997 of 1 | by hand: 2 sin 0.1 = 0.19967, as in [5] |
| s7, "More space sites" | r∞ > 1 for N_s from 1 to 200; log r∞ = 1.39 × 10⁻³ and 5.25 × 10⁻² | `section5_A.out` line 2 |
| s7, "More space sites" | log r∞ = 1.46, 3.15, 11.2, 19.8 at N_s = 8, 27, 90, 160 | `section5_B.out` lines 2 and 3 (64 and 128 angles) |
| s7, "Finite β" | -0.202(6), -0.3149(6), -0.3149(4) at β = 1, 8, 64 | `gram_finite_beta.out` lines 2 to 4 |
| s7, "Finite β" | -0.3158 for K∞ | `gram_limit.out` lines 2 and 3 |

Not figures in the paper, but checks of its formulas:

| Formula | Output line |
|---|---|
| (5), and det D = 0 where det X < 0 | `paper_check.out` line 2: worst relative error 4.5e-13; 94 fields with det X < 0, largest abs(det D) 3.0e-14 |
| (6) and (8) | `paper_check.out` line 3 |
| Corollary 2 at 3999 masses, for the length in (4) and the 30 after it; the free field | `paper_check.out` lines 4 and 5 |
| (9) | `paper_check.out` line 7 (496 rings); `exact.out` line 16 (400 rings) |
| Theorem 4 (b), formula against full matrix | `direct.out` lines 5, 8, 11 |
| Theorem 5, the formula for L ≥ 5 against the full matrix | `two_sites.out` lines 6 to 13 |
| (11) without the signs of b, which must fail when they differ | `signs_seed1.out` lines 3 to 18, "unsigned (control)" |
| the sign in Step 4 of Theorem 6 | `signs_and_symmetry.out` lines 2 and 3 |
| the map from m to 4 - m | `signs_and_symmetry.out` line 4 |
| zero modes of the free field for 2 < m < 4 | `signs_and_symmetry.out` lines 5 to 16 |
| Lemma 7 (a), full rank at eleven masses, N_s = 1 to 6 and 8; control at m = 2 must fail | `rank7.out` lines 2 to 12; control line 13 |
