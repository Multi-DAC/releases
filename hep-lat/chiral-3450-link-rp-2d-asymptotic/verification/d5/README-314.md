# Folder for letter 314: D5 analytic

- `D5-ANALYTIC.md`: the proof text.
- `d5.py`: the D5 run's script from letter 305, unchanged. fock_check.py and fock2.py import it from this folder.

## How to run (single-threaded, -I -B, from this folder)

- `fock_check.py`: S1 (closed form) and S2 (exact transport against d5.py), L = 8, 16. Writes out-fock-check.log.
- `fock2.py a`: the Fock form against exact transport, the closure defect, and the Fourier rate, L = 8, 12, 16. Writes out-fock2-a.log.
- `fock2.py c 8 12 16 24 32 64 128`: r_L(h_1). Writes rL_<L>.npy (binary, not attached) and out-fock2-c.log.
- `d5_l1opt.py`: D5' with the L^1-optimal lambda, from rL_<L>.npy. Writes out-d5-l1opt.log.
- `fock3.py 16 32 64 128`: S6 (bosonisation), S7 (vacuum), S8 (dispersion), rho_2 and A_inf. Writes out-fock3.log.
- `fock4.py [s4|s9|s10]`: S4 (strip width delta_0 and the zero region), S9 (charge offset) and S10 (C_flat). Writes out-fock4.log (s4, s10) and out-fock4-s9.log (s9).

## Three known defects in the logs, so you do not trip on them

1. **out-fock2-c.log, the lines "L1 with median lambda (D5's statistic)".** These come from a bug: the code treats the ratio r/zf as if it were Zbar. Ignore them. d5_l1opt.py replaces them. The "(c)" lines are correct.
2. **out-fock4.log, its S9 block.** It was written before the fix: the comparison used the finite-difference J = 6.2897 at eps = 1e-6, which is under-resolved. out-fock4-s9.log is the current S9; it uses the proved J = 2 pi and shows (beta(eps) - pi)/eps bounded. The S4 and S10 blocks of out-fock4.log stand. The numpy RuntimeWarning lines at the top come from the S4 grid scan overflowing cos at large Im k_0. They are harmless.
3. **out-fock2-a.before-rate-fix.log** is not attached. It printed a Fourier rate of 0.02, a fit to the round-off floor. The fit threshold is now 1e-9, and out-fock2-a.log shows 0.854 for every column.
