# Every computed figure in the paper, and the output line that prints it

All scripts are in this folder; those of the second program are in `second_program/`. The outputs are from fresh runs on 22 December
2026, with Python 3.12, numpy 2.5.3, scipy 1.18.1 and mpmath 1.3.0. The first line of each `.out` is the command and the
last is the exit code and run time. Line numbers count that first line as line 1.

| Paper | Figure | Script, output line |
|---|---|---|
| s2, proof of Proposition 1 | the scalings, (3), (4) | `prop1_curve.out` lines 2 to 9, 10, 11 |
| s2, "The inequality" | the identities for c_0, c_1, N, N - P, 4β; the lower bound on Δ | `prop1_proof.out` lines 6 to 11; the inequalities on 4 million random points, lines 12 to 21 |
| s2, end of the proof | 21.2, 15.8; 112A² - 121A + 60 > 0 | `prop1_proof.out` line 22: 21.16, 15.72, discriminant -12239 |
| s2, Remark (ii) | a²/D = 1760; lowest eigenvalue -5.5 × 10⁻⁵ at E = 0; the others above 1; +0.16 with d_w fixed | `nowall_exact.out` line 5: 1764, -5.5213e-05, next 1.1092, 0.1632 |
| s2, Remark (ii) | -2.15 × 10⁻³ at E/D = 7.3 × 10⁻⁵ | `nowall_exact.out` line 7 |
| s3, (8) | the last factor is at least 9⁷ | by hand in the text; `phi_sup.out` line 2 finds 0.9986 as the largest value on a grid |
| s3, end of the proof for zero shears | Φ ≤ 8.614 × 10⁹; 10^-32.38 | `prop2_holder.out` line 3: 8.6138e+09, 1e-32.383 |
| s3, proof with shears | Φ ≤ 8.87 × 10⁹ and 10^-32.55 for d_w up to 0.017, h = 0.0119 | `prop2_holder.out` line 5: 8.861e+09, 1e-32.543 |
| s3, proof with shears | n₂ = 0 has no solution | by hand in the text; `prop2_n2zero.out` lines 2 to 6 |
| s3, after the proof | abs(d_w) < 0.017 and abs(W d_w/F) ≤ 0.0027 on the list | `list_shares.out` line 2: 1.69e-02, 2.63e-03 |
| s3, after the proof | largest Φ found: 8.349 × 10⁹, and 8.7 × 10⁹ with shears | `phi_sup.out` lines 3 and 7 |
| s3, "Both integers matter" | k from 1 to 0.1: ŵ at 0.333; 10^-31.1 to 10^-45.1; k¹⁴ | `k_lowered.out` line 7; at k = 1, `vref.out` line 8 and `list_spacing.out` line 5 (1e-31.142) |
| s3, "Windings" | 1.28 × 10³, 8.7 × 10², 0.7855 | `windings.out` lines 3 and 2: 1276.22, 862.65, 0.785409 |
| s3, "Windings" | 4.4 × 10⁻⁵ to 9.9 × 10⁻⁴ on the list; about 5 × 10⁻¹² at the published solution | `windings.out` lines 13 and 14; 4.644e-12, and 4.755e-12 in a separate calculation of Wren's that is not filed |
| s4, control | 7.02 × 10⁻³⁵; rise 4.55 × 10⁻³⁶; -1.15 × 10⁻³⁶; 4.42 × 10⁻³⁶ | `vref.out` lines 3, 5, 6, 7; `second_program/potential.out` lines 16, 23, 24, 25 |
| s4 | 201 values of n₁, from 2/3 to 802/3; g₀ from 79856 to 2776 | `list_spacing.out` line 2; `second_program/sectors.out` line 5 |
| s4 | about 12,000 minima, from five and from fifteen values of n₁ | `list_window.out` line 7: 12009; `second_program/sectors.out` line 42: 12184 |
| s4 | at least 4.7 × 10⁻³⁶ per step of 8 | `list_spacing.out` line 3: 4.769e-36, from the slope at V = 0; `second_program/sectors.out` line 7: 4.7369e-36, between two neighbouring energies |
| s4, table | the four smallest energies, with abs(Cas) | `list_smallest.out` lines 3 to 6; `second_program/sectors.out` lines 11 to 14, and on a finer grid lines 121 to 128 |
| s4 | minima in the eleven variables including b | `second_program/sectors.out` line 9 (curvature in b at all 201 crossings) and "min_eig" in lines 11 to 14 |
| s4 | 3.5 × 10⁻³⁸ expected for random offsets | `list_spacing.out` line 4 |
| s4, "Other choices" | 1.1 × 10⁻³², 1.0 × 10⁻³³, 1.2 × 10⁻³⁰ | `list_others.out` lines 7, 10, 4; `second_program/sectors.out` lines 85, 106, 61 |
| s5, "Corrections" | 66 to 192 parts per million | `list_spacing.out` line 3 |
| s5, "Corrections" | about 30 at each of the 402 crossings; one per 3.5 × 10⁻³⁸ | `list_window.out` line 7; `list_spacing.out` line 4 |
| s5, "Corrections" | up to four steps | by hand: 279/66 = 4.2 |
| s5, "Corrections" | 10⁸² | by hand: 3.5 × 10⁻³⁸ / 10⁻¹²⁰ |
| s5, "Scope" | for 44/3: Φ ≤ 2.76 × 10⁹, 10⁻²⁶; 2.24 × 10⁹, 10^-24.8 | `prop2_holder.out` line 8: 2.7587e+09, 1e-25.954; `phi_sup.out` line 4: 2.2378e+09, 1e-24.77 |
| s5, "Scope" | 18 of 128 random starts, and 15 of 64 | `random_1.out` to `random_4.out` line 2: 5 of 32, 7 of 34, 3 of 31, 3 of 31; `second_program/random_starts.out` line 2 |

The 279 parts per million, the four published energies and the flux classes are taken from arXiv:2612.30255.
